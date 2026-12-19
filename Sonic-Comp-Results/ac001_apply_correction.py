#!/usr/bin/env python3
"""
ac001_apply_correction.py - correct CSAT3 sonic winds (INSTRUMENT coordinates) for the motion of the tower, using the AC001 IMU.
No plotting; needs only numpy and scipy, so it runs on a Raspberry Pi or any Linux server.

    sudo apt install python3-numpy python3-scipy        (or: pip install numpy scipy)

    python3 ac001_apply_correction.py --imu AC001_20261217a.txt AC001_20261217b.txt --sonic-dir /data/sonic --out corrected

READS     --imu          AC001 text logs ("... AC001,C,ax,ay,az,gx,gy,gz", m/s2 and rad/s), one or several files, any order
          --sonic-dir    NCAR hourly files isfs_instrument_hr_*.nc (60 samples/s, winds in the sonic's own axes u, v, w)
WRITES    corrected/<name>_corrected.nc   the same file with u, v, w of the chosen sonic corrected, plus the platform velocity that was
                                          added (u_plat_32m_tt ...) and a flag (corr_ok_32m_tt: 1 = corrected, 0 = left as recorded)
          corrected/report.csv            per 30-minute window: wind, u*, TKE, heat flux raw and corrected, platform motion, its share of
                                          the wind variance, IMU shaking

THE CORRECTION (the same as in the study)
    A sonic measures the wind relative to itself, so a moving sonic reads  true wind - its own velocity.  Add that velocity back:

        V      = integral of the IMU acceleration, keeping only f >= 0.1 Hz        V(f) = A(f) / (i 2 pi f)
        V_rot  = (omega - mean omega) x r        gyro rate x lever arm r (IMU -> centre of the sonic's measuring volume)
        V_plat = V + V_rot
        (u_p, v_p, w_p) = (-V_plat_x, -V_plat_y, +V_plat_z)        the IMU is turned 180 degrees about the vertical against the sonic
        u_corrected = u + u_p ,  v_corrected = v + v_p ,  w_corrected = w + w_p

    The IMU time stamps are late by --offset-ms, so the IMU value used at sonic time t is the one stamped at t + offset.
    Samples where the IMU has a gap (more than 0.5 s), or within 20 s of the end of a gap or of the IMU record, are left as recorded
    (the high-pass needs context). Missing values stay missing.

OPTIONS   --offset-ms 626            how late the IMU time stamps are          --highpass-hz 0.1       integration cut-off (see below)
          --sonic 32m_tt             which sonic the IMU is on                --lever-arm-in 19.5 0 -0.75
          --skip-below-mms2 20       optional: leave the wind alone while the IMU shaking (30 s, 1 to 10 Hz) is under this; the IMU's
                                     noise floor is about 14, below it the "correction" is only sensor noise (about 1 mm/s)
          --no-netcdf                write report.csv only            --quiet

CHECKED against the study script on 17 Dec 2026 (24 h of IMU, three sonic hours of 0.1 to 13.6 m/s): u*, TKE and platform motion agree to
3 to 4 digits; the corrected winds agree to about 2 mm/s RMS (0.2% of the wind). That residual is the 0.1 to 0.5 Hz range, where integrating an
accelerometer is inherently uncertain (tilt and gravity leak in); u* changes by at most 0.12% for any cut-off from 0.1 to 0.5 Hz. A 0.5 Hz
cut-off is NOT recommended: it removes the tower's 0.44 Hz resonance in x. On a laptop: 24 h of IMU plus 3 sonic hours in 19 s and 0.44 GB;
a Raspberry Pi will be several times slower (the IMU text is the slow part, about 9 s per 250 MB file here) and needs about 0.5 GB free.

NOT INCLUDED: the "data-learned" correction of the study (a diagnostic that mostly removes real wind), the timing-offset estimator (on this
installation it is only good to about +-200 ms, and the fluxes do not depend on it), tilt correction (the sonic files are not tilt-corrected),
and any plotting. Scalar variables of the input (base_time) are kept as global attributes (scalar_base_time) because scipy's NetCDF writer
corrupts the record variables when a scalar is written next to them.
"""
import argparse
import calendar
import datetime as dt
import glob
import os
import re
import sys
import time
from array import array

import numpy as np
from scipy import signal
from scipy.io import netcdf_file

try:
    from scipy.fft import next_fast_len, rfft, irfft, rfftfreq
except ImportError:                                                  # old scipy (older Raspberry Pi OS)
    from scipy.fftpack import next_fast_len
    from numpy.fft import rfft, irfft, rfftfreq

# =============================================================================
#  INSTALLATION SETTINGS (this mount)
# =============================================================================
LEVER_ARM_IN = (19.5, 0.0, -0.75)    # IMU -> centre of the sonic's measuring volume, inches, in the IMU's axes (x toward the sonic head, y left, z up)
IMU_TO_SONIC = (-1.0, -1.0, 1.0)     # IMU x = -u, IMU y = -v, IMU z = +w (fixed by the mounting)
OFFSET_MS = 626.0                    # how late the IMU time stamps are (median of 31 of 192 estimates on 17 Dec 2026, range 485 to 891 ms)
HIGHPASS_HZ = 0.1                    # slower motion cannot be told from accelerometer offset and tilt, and would drift when integrated
SONIC = "32m_tt"                     # the sonic the IMU is mounted on
VAZ_DEG = 267.0                      # NCAR rotation angle of this sonic: only used to give wind directions as compass bearings in report.csv
# =============================================================================
GAP_S = 0.5                          # an IMU gap longer than this splits the record
EDGE_S = 20.0                        # seconds next to a true IMU gap or record end that are left uncorrected
PAD_S = 120.0                        # IMU context read on both sides of each sonic file
MIN_SEG_S = 60.0                     # shorter IMU stretches are not used
FILL = 1.0e30                        # |value| above this is a missing value (the files use 9.97e36)
VERSION = "1.0"


def say(msg, quiet=False):
    if not quiet:
        print(msg, file=sys.stderr)
        sys.stderr.flush()


# ----------------------------------------------------------------------------- IMU
def read_imu(paths, tag="C", clock_hours=0.0, quiet=False):
    """All AC001 logs -> (time in epoch seconds UTC on a steady clock, values float32 [n, 6]); sorted, duplicates dropped."""
    key = "," + tag + ","
    t, v = array("d"), array("f")
    day_cache = {}
    for path in paths:
        t0 = time.time()
        n0 = len(t)
        with open(path, "r", errors="ignore") as fh:
            for line in fh:
                if key not in line:
                    continue                                       # header, STAT and reply lines
                p = line.split()
                fields = p[-1].replace("\\r\\n", "").strip().split(",")
                if len(fields) != 8:
                    continue
                try:
                    dk = (p[0], p[1], p[2])
                    if dk not in day_cache:
                        day_cache[dk] = float(calendar.timegm(dt.date(int(p[0]), int(p[1]), int(p[2])).timetuple()))
                    hh, mm, ss = p[3].split(":")
                    tt = day_cache[dk] + int(hh) * 3600 + int(mm) * 60 + float(ss)
                    vv = [float(x) for x in fields[2:]]
                except ValueError:
                    continue
                t.append(tt)
                v.extend(vv)
        say("  %s: %d samples in %.0f s" % (os.path.basename(path), len(t) - n0, time.time() - t0), quiet)
    if len(t) == 0:
        sys.exit("No '%s' data lines found in the IMU files." % tag)
    t = np.frombuffer(t, dtype=np.float64) - clock_hours * 3600.0
    v = np.frombuffer(v, dtype=np.float32).reshape(-1, 6)
    if not (np.diff(t) > 0).all():                                  # several files in any order, or overlapping files
        order = np.argsort(t, kind="stable")
        t, v = t[order], v[order]
        keep = np.concatenate([[True], np.diff(t) > 0])             # drop duplicate or backwards stamps
        t, v = t[keep], v[keep]
    return regular_timeline(t), v


def regular_timeline(t):
    """The IMU samples at a steady rate but the logger stamped each line on ARRIVAL (jittery). A straight-line fit of
    'sample number -> time' through each gap-free stretch gives a clean timeline."""
    n = len(t)
    cuts = np.nonzero(np.diff(t) > GAP_S)[0] + 1
    edges = np.concatenate([[0], cuts, [n]])
    out = np.empty(n)
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a < 3:
            out[a:b] = t[a:b]
            continue
        x = np.arange(b - a, dtype=float)
        y = t[a:b] - t[a]
        xm, ym = x.mean(), y.mean()
        x -= xm
        slope = float(np.dot(x, y - ym) / np.dot(x, x))             # least-squares line through (sample number, time)
        out[a:b] = t[a] + ym + slope * x
    return out


# ----------------------------------------------------------------------------- the physics
def integrate_hp(A, fs, hp_hz):
    """Integrate acceleration once with an FFT, keeping only motion faster than hp_hz."""
    n = len(A)
    N = next_fast_len(n)
    f = rfftfreq(N, 1.0 / fs)
    H = np.zeros(len(f), complex)
    keep = f >= hp_hz
    H[keep] = 1.0 / (1j * 2 * np.pi * f[keep])
    out = np.empty((n, A.shape[1]))
    for k in range(A.shape[1]):
        x = np.zeros(N)
        x[:n] = A[:, k] - A[:, k].mean()
        out[:, k] = irfft(rfft(x) * H, N)[:n]
    return out


def platform_velocity(t_imu, imu, t_son, offset_s, lever, hp_hz, gate_mms2=0.0):
    """Platform velocity at the sonic's measuring centre, in the sonic's axes, at the sonic sample times.
    Returns pv [3, n] (NaN where it could not be computed), shake [n] (1-10 Hz IMU acceleration magnitude, m/s2) and ok [n] (bool)."""
    n = len(t_son)
    pv = np.full((3, n), np.nan)
    shake = np.full(n, np.nan)
    a, b = t_son[0] + offset_s - PAD_S, t_son[-1] + offset_s + PAD_S
    i0, i1 = int(np.searchsorted(t_imu, a)), int(np.searchsorted(t_imu, b))
    if i1 - i0 < 100:
        return pv, shake, np.zeros(n, bool)
    tt, xx = t_imu[i0:i1], imu[i0:i1].astype(float)
    cuts = np.nonzero(np.diff(tt) > GAP_S)[0] + 1
    edges = np.concatenate([[0], cuts, [len(tt)]])
    for s0, s1 in zip(edges[:-1], edges[1:]):
        if tt[s1 - 1] - tt[s0] < MIN_SEG_S:
            continue
        ts_, xs = tt[s0:s1], xx[s0:s1]
        fs = 1.0 / np.median(np.diff(ts_))
        A, G = xs[:, :3], xs[:, 3:]
        Vs = integrate_hp(A, fs, hp_hz) + np.cross(G - G.mean(axis=0), lever)
        sos = signal.butter(4, [1.0, min(10.0, 0.45 * fs)], btype="band", fs=fs, output="sos")
        band = signal.sosfiltfilt(sos, A - A.mean(axis=0), axis=0)
        mag = np.sqrt((band ** 2).sum(axis=1))
        sonic_time = ts_ - offset_s                                  # the IMU stamps are late
        lo = sonic_time[0] + (EDGE_S if (s0 > 0 or i0 == 0) else 0.0)               # true gap or record start: leave the edge alone
        hi = sonic_time[-1] - (EDGE_S if (s1 < len(tt) or i1 == len(t_imu)) else 0.0)  # (the padding around the file is not an edge)
        m = (t_son >= lo) & (t_son <= hi)
        if not m.any():
            continue
        for k in range(3):
            pv[k, m] = IMU_TO_SONIC[k] * np.interp(t_son[m], sonic_time, Vs[:, k])
        shake[m] = np.interp(t_son[m], sonic_time, mag)
        if gate_mms2 > 0:                                            # optional: no correction while the IMU only measures its own noise
            kk = max(int(30 * fs), 1)
            cs = np.concatenate([[0.0], np.cumsum(mag ** 2)])
            rms30 = np.sqrt((cs[kk:] - cs[:-kk]) / kk)
            rms30 = np.concatenate([np.full(kk // 2, rms30[0]), rms30, np.full(len(mag) - len(rms30) - kk // 2, rms30[-1])])
            g = np.interp(t_son[m], sonic_time, rms30) * 1000.0 < gate_mms2
            idx = np.nonzero(m)[0][g]
            pv[:, idx] = np.nan
    return pv, shake, np.isfinite(pv[0])


def window_stats(u, v, w, tc, th):
    """u*, TKE and heat flux of one window; the horizontal axes are turned into the mean wind (angle th)."""
    ua = u * np.cos(th) + v * np.sin(th)
    va = -u * np.sin(th) + v * np.cos(th)
    ua, va, wa = ua - ua.mean(), va - va.mean(), w - w.mean()
    return ((np.mean(ua * wa) ** 2 + np.mean(va * wa) ** 2) ** 0.25, 0.5 * (ua.var() + va.var() + wa.var()), float(np.mean(wa * (tc - tc.mean()))))


# ----------------------------------------------------------------------------- sonic files
def attr_str(a):
    return a.decode() if isinstance(a, bytes) else str(a)


def read_sonic(path, suffix):
    nc = netcdf_file(path, "r", mmap=False)
    try:
        coords = attr_str(nc._attributes.get("wind3d_horiz_coordinates", b"")).lower()
        if coords and "inst" not in coords:
            sys.exit("%s: the winds are in '%s' coordinates. This script is for instrument-coordinate files only." % (os.path.basename(path), coords))
        names = list(nc.variables)
        for c in "uvw":
            if "%s_%s" % (c, suffix) not in names:
                have = sorted({n[2:] for n in names if n.startswith("u_")})
                sys.exit("%s: no sonic '%s'. Available: %s" % (os.path.basename(path), suffix, ", ".join(have)))
        units = attr_str(nc.variables["time"]._attributes.get("units", b""))
        m = re.search(r"since\s+(\d{4})-(\d{2})-(\d{2})[ T](\d{2}):(\d{2}):(\d{2})", units)
        if not m:
            sys.exit("%s: cannot read the time units '%s'" % (os.path.basename(path), units))
        y, mo, d, h, mi, s = [int(x) for x in m.groups()]
        origin = calendar.timegm(dt.datetime(y, mo, d, h, mi, s).timetuple())
        sec = np.array(nc.variables["time"].data, dtype=float)
        interval = float(nc.variables["time"]._attributes.get("interval(sec)", 1.0))
        shape = nc.variables["u_" + suffix].data.shape
        ns = shape[1]
        starts = origin + sec - interval / 2.0                       # 'time' is the MIDDLE of each 1-second interval (NCAR convention)
        t = (starts[:, None] + (np.arange(ns)[None, :] + 0.5) * (interval / ns)).ravel()
        data = {c: np.array(nc.variables["%s_%s" % (c, suffix)].data, dtype=float).ravel() for c in "uvw"}
        tcn = "tc_" + suffix
        data["tc"] = np.array(nc.variables[tcn].data, dtype=float).ravel() if tcn in names else np.full(len(t), np.nan)
        ldn = "ldiag_" + suffix
        data["ldiag"] = np.array(nc.variables[ldn].data, dtype=float).ravel() if ldn in names else np.zeros(len(t))
    finally:
        nc.close()
    return t, data, shape, ns / interval


def write_corrected(src_path, out_path, suffix, corrected, pv, ok, info):
    """Copy every variable and attribute of the input and replace u, v, w of the chosen sonic; add the platform velocity and a flag."""
    src = netcdf_file(src_path, "r", mmap=False)
    dst = netcdf_file(out_path, "w")
    scalars = {}
    try:
        for name, ln in sorted(src.dimensions.items(), key=lambda kv: kv[1] is not None):          # the unlimited (time) dimension first
            dst.createDimension(name, ln)
        for name, var in src.variables.items():
            data = np.array(var.data)
            if name in ("%s_%s" % (x, suffix) for x in "uvw"):
                data = corrected[name[0]].reshape(data.shape).astype(data.dtype)
            if var.dimensions == ():
                # scipy's NetCDF writer corrupts the record variables (time) when a scalar such as base_time is written next to them,
                # so scalars are kept as global attributes instead (readers use the 'time' units for the origin anyway)
                scalars["scalar_" + name] = data.item()
                continue
            v = dst.createVariable(name, var.data.dtype, var.dimensions)
            v[:] = data
            for k, a in var._attributes.items():
                setattr(v, k, a)
            if name in ("%s_%s" % (x, suffix) for x in "uvw"):
                v.platform_motion_corrected = np.int32(1)
        shape = src.variables["u_" + suffix].data.shape
        dims = src.variables["u_" + suffix].dimensions
        for k, c in enumerate("uvw"):
            v = dst.createVariable("%s_plat_%s" % (c, suffix), "f", dims)
            v[:] = np.nan_to_num(pv[k]).reshape(shape).astype("f")
            v.units = "m/s"
            v.long_name = "Platform velocity added to %s (IMU, rigid body), sonic axes" % c
        v = dst.createVariable("corr_ok_" + suffix, "b", dims)
        v[:] = ok.reshape(shape).astype("b")
        v.long_name = "1 = platform-motion correction applied, 0 = left as recorded"
        for k, a in src._attributes.items():
            setattr(dst, k, a)
        for k, a in scalars.items():
            setattr(dst, k, a)
        old = attr_str(src._attributes.get("history", b"")).strip()
        dst.history = (old + "\n" if old else "") + "Platform-motion correction (ac001_apply_correction.py %s): %s" % (VERSION, info)
        dst.platform_motion_correction = info
    finally:
        src.close()
        dst.close()


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description="Correct instrument-coordinate CSAT3 winds for tower motion, using the AC001 IMU.")
    ap.add_argument("--imu", nargs="+", required=True, help="AC001 text log(s)")
    ap.add_argument("--sonic-dir", default=".", help="folder with the sonic NetCDF files")
    ap.add_argument("--pattern", default="isfs_instrument_hr_*", help="file name pattern in --sonic-dir (default: %(default)s)")
    ap.add_argument("--out", default="corrected", help="output folder")
    ap.add_argument("--sonic", default=SONIC, help="sonic the IMU is on (default: %(default)s)")
    ap.add_argument("--offset-ms", type=float, default=OFFSET_MS, help="how late the IMU time stamps are (default: %(default)s)")
    ap.add_argument("--highpass-hz", type=float, default=HIGHPASS_HZ, help="slower motion is ignored (default: %(default)s)")
    ap.add_argument("--lever-arm-in", type=float, nargs=3, default=list(LEVER_ARM_IN), metavar=("X", "Y", "Z"), help="IMU -> sonic centre, inches, IMU axes")
    ap.add_argument("--skip-below-mms2", type=float, default=0.0, help="optional: leave the wind alone while the 30 s IMU shaking (1-10 Hz) is below this (mm/s2); the IMU noise floor is about 14")
    ap.add_argument("--tag", default="C", help="IMU profile tag in the log lines (C = 60 Hz chip profile)")
    ap.add_argument("--imu-clock-hours", type=float, default=0.0, help="hours the IMU log clock is ahead of UTC")
    ap.add_argument("--no-netcdf", action="store_true", help="calculate and write report.csv only")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()
    q = args.quiet

    imu_files = []
    for a in args.imu:
        imu_files += sorted(glob.glob(a)) if any(ch in a for ch in "*?[") else [a]
    imu_files = [f for f in imu_files if os.path.isfile(f)]
    if not imu_files:
        sys.exit("No IMU files found.")
    sonic_files = [f for f in sorted(glob.glob(os.path.join(args.sonic_dir, args.pattern))) if os.path.splitext(f)[1].lower() in (".nc", "")]
    if not sonic_files:
        sys.exit("No sonic files matching %s in %s" % (args.pattern, args.sonic_dir))
    os.makedirs(args.out, exist_ok=True)
    lever = np.array(args.lever_arm_in, float) * 0.0254
    offset = args.offset_ms / 1000.0
    t_start = time.time()

    say("Reading the IMU ...", q)
    t_imu, imu = read_imu(imu_files, args.tag, args.imu_clock_hours, q)
    say("  IMU record: %s to %s UTC (%.2f h)" % (dt.datetime.fromtimestamp(t_imu[0], dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S"),
                                              dt.datetime.fromtimestamp(t_imu[-1], dt.timezone.utc).strftime("%H:%M:%S"), (t_imu[-1] - t_imu[0]) / 3600), q)
    info = "IMU rigid-body velocity (integral of acceleration, high-pass %.2f Hz, plus gyro x lever arm %s m), timing offset %.0f ms, sonic axes u=-x v=-y w=+z" % (
        args.highpass_hz, ",".join("%.4f" % x for x in lever), args.offset_ms)

    rows = []
    for k, path in enumerate(sonic_files, 1):
        base = os.path.basename(path)
        t0 = time.time()
        t_son, d, shape, fs = read_sonic(path, args.sonic)
        if t_son[-1] < t_imu[0] or t_son[0] > t_imu[-1]:
            say("[%d/%d] %s: outside the IMU record, skipped" % (k, len(sonic_files), base), q)
            continue
        pv, shake, ok = platform_velocity(t_imu, imu, t_son, offset, lever, args.highpass_hz, args.skip_below_mms2)
        miss = ~np.isfinite(d["u"]) | (np.abs(d["u"]) > FILL) | (np.abs(d["v"]) > FILL) | (np.abs(d["w"]) > FILL)
        apply = ok & ~miss
        corrected = {}
        for i, c in enumerate("uvw"):
            x = d[c].copy()
            x[apply] = x[apply] + pv[i][apply]
            corrected[c] = x
        # report: 30-minute windows
        nw = int(1800 * fs)
        sb = signal.butter(4, [0.2, 10.0], btype="band", fs=fs, output="sos")
        for s in range(0, len(t_son) - nw + 1, nw):
            sl = slice(s, s + nw)
            if t_son[s + nw - 1] - t_son[s] > 1.01 * nw / fs or miss[sl].mean() > 0.05:
                continue
            raw = {c: np.where(miss[sl], np.nan, d[c][sl]) for c in "uvw"}
            for c in "uvw":                                   # fill the few missing samples by interpolation for the statistics
                bad = ~np.isfinite(raw[c])
                if bad.any():
                    raw[c][bad] = np.interp(np.nonzero(bad)[0], np.nonzero(~bad)[0], raw[c][~bad])
            tcw = np.where(np.abs(d["tc"][sl]) > FILL, np.nan, d["tc"][sl])
            badt = ~np.isfinite(tcw)
            if badt.any():                                    # missing temperature samples: use the mean (they do not matter for the heat flux)
                tcw = np.where(badt, np.nanmean(tcw) if (~badt).any() else 0.0, tcw)
            cor = {c: raw[c] + np.where(apply[sl], np.nan_to_num(pv[i][sl]), 0.0) for i, c in enumerate("uvw")}
            mu, mv = raw["u"].mean(), raw["v"].mean()
            th = np.arctan2(mv, mu)
            r0 = window_stats(raw["u"], raw["v"], raw["w"], tcw, th)
            r1 = window_stats(cor["u"], cor["v"], cor["w"], tcw, th)
            wrms, prms = {}, {}
            for i, c in enumerate("uvw"):
                wrms[c] = 1000 * float(np.std(signal.sosfiltfilt(sb, raw[c])))
                prms[c] = 1000 * float(np.std(signal.sosfiltfilt(sb, cor[c] - raw[c])))
            sh = shake[sl][np.isfinite(shake[sl])]
            rows.append([base, dt.datetime.fromtimestamp(t_son[s], dt.timezone.utc).strftime("%Y-%m-%d %H:%M"), np.hypot(mu, mv),
                         (np.degrees(np.arctan2(-mu, -mv)) + VAZ_DEG) % 360.0, 1000 * float(np.sqrt(np.mean(sh ** 2))) if len(sh) else float("nan"),
                         r0[0], r1[0], r0[1], r1[1], r0[2], r1[2], prms["u"], prms["v"], prms["w"], wrms["u"], wrms["v"], wrms["w"],
                         100 * (prms["u"] / wrms["u"]) ** 2, 100 * (prms["v"] / wrms["v"]) ** 2, 100 * (prms["w"] / wrms["w"]) ** 2, 100 * apply[sl].mean()])
        if not args.no_netcdf:
            out_path = os.path.join(args.out, os.path.splitext(base)[0] + "_corrected.nc")
            write_corrected(path, out_path, args.sonic, corrected, pv, apply, info)
        say("[%d/%d] %s: corrected %.1f%% of the samples, platform motion RMS u %.1f v %.1f w %.1f mm/s (%.0f s)" % (
            k, len(sonic_files), base, 100 * apply.mean(), *[1000 * float(np.nanstd(np.where(apply, pv[i], np.nan))) for i in range(3)], time.time() - t0), q)

    head = ("file,window_start_utc,mean_wind_ms,wind_from_deg,imu_shaking_mms2,ustar_raw,ustar_corrected,tke_raw,tke_corrected,wtc_raw,wtc_corrected,"
            "platform_rms_u_mms,platform_rms_v_mms,platform_rms_w_mms,wind_rms_u_mms,wind_rms_v_mms,wind_rms_w_mms,share_u_pct,share_v_pct,share_w_pct,corrected_pct")
    with open(os.path.join(args.out, "report.csv"), "w") as fh:
        fh.write(head + "\n")
        for r in rows:
            fh.write(",".join([r[0], r[1]] + ["%.5g" % x for x in r[2:]]) + "\n")
    say("Done in %.0f s. %d windows in %s" % (time.time() - t_start, len(rows), os.path.join(args.out, "report.csv")), q)


if __name__ == "__main__":
    main()
