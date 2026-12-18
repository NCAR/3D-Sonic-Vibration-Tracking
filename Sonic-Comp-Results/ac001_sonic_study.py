#!/usr/bin/env python3
r"""
ac001_sonic_study.py  -  ONE script: compare an AC001 IMU with the sonic anemometer it is mounted on, and draw the figure set.

WHAT YOU GET (in the --out folder)
  fig1_reynolds_decomposition.png   what "turbulence" and a "flux" look like (teaching figure, real data)
  fig2_conditions.png               wind speed, direction, and how hard the IMU mount shakes
  fig3_spectra.png                  power spectra of the wind (with the -2/3 slope) and of the IMU
  fig4_coherence.png                where the sonic and the IMU move together
  fig5_motion_size.png              is the tower motion big enough to matter?
  fig6_flux_cospectrum_ogive.png    does it change the flux?
  fig7_timing_offset.png            (appendix) how late the IMU time stamps are
  fig8_spectra_before_after.png     the wind spectra before and after the correction
  fig9_example_timeseries.png       a 30-second stretch with strong platform motion, before and after the correction
  summary.txt, numbers.json, windows.csv   every number quoted in the paper

HOW TO RUN (everything else is built in; see INSTALLATION SETTINGS below)
  python ac001_sonic_study.py --imu AC001_20261217.txt --sonic-dir "C:\path\to\sonic" --out figures

  --imu         one AC001 text file, several files (joined in time order) or a folder of AC001*.txt files
  --sonic-dir   the folder with the sonic NetCDF files (isfs_instrument_hr_*, isfs_qc_tiltcor_hr_* ...); the right hours and the right sonic
                are found automatically, and the sonic files outside the IMU's time span are ignored

REQUIRES  Python 3.9+, numpy, scipy, matplotlib      (pip install numpy scipy matplotlib)
          Works for a record of any length. A test on 18 hours took about 80 seconds and 1.1 GB of memory, so 24 hours should
          need about 2 minutes and 1.5 GB (use 64-bit Python).

NOTES FOR READING THE RESULT
  * The "data-learned correction" is a DIAGNOSTIC, not a way to clean the wind: it cannot tell tower motion that disturbs the
    sonic from wind that pushes the tower. The physical correction (IMU velocity + rotation x lever arm) is the one to trust.
  * Over 24 hours the stability of the air changes (day and night), which changes the shape of the spectra and cospectra.
    Figures 3 and 6 average windows of different stability; look at the numbers in windows.csv too.
"""
import argparse
import struct
from array import array
import datetime as dt
import glob
import json
import os
import re
import sys
import time

import numpy as np
from scipy import fft as sfft
from scipy import signal

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates
import matplotlib.pyplot as plt

# =============================================================================
#  INSTALLATION SETTINGS: set once for this mount, then forget
# =============================================================================
LEVER_ARM_IN = (19.5, 0.0, -0.75)    # IMU -> centre of the sonic's measuring volume, inches, IMU axes (x forward, y left, z up)
BOOM = ("1.5m", "8in", "21in")       # total boom length, length clamped inside the tower, boom free end to the sonic centre
HEADING = "file-90"                  # bearing of the IMU's +x axis: the sonic file's rotate_degrees minus 90 = head facing south
IMU_TO_SONIC = (-1.0, -1.0, 1.0)     # the IMU axes on the sonic's own axes (instrument coordinates): IMU x = -u, IMU y = -v, IMU z = +w
                                     # (the IMU +x faces the sonic head, the CSAT3 +u points the other way; both are level and fixed together)
VAZ_FALLBACK = 267.0                 # NCAR rotation angle of this 32 m sonic, used only if a sonic file carries no rotate_degrees
# =============================================================================

UTC = dt.timezone.utc
IMU_CH = ["ax", "ay", "az", "gx", "gy", "gz"]
BANDS = [(0.05, 0.5), (0.5, 1.0), (1.0, 3.0), (3.0, 6.0), (6.0, 10.0), (10.0, 30.0)]    # Hz
PHYS_BANDS = [(0.2, 1.0), (1.0, 6.0), (0.2, 10.0)]
COL = {"u": "#c0392b", "v": "#27ae60", "w": "#2471a3", "raw": "#6b6b6b", "phys": "#d35400", "stat": "#2471a3", "imu": "#333333",
       "shade": "#fdebd0", "good": "#d5f5e3"}
plt.rcParams.update({"font.size": 11, "axes.titlesize": 12, "axes.titleweight": "bold", "axes.grid": True, "grid.alpha": 0.25,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 100, "savefig.dpi": 150, "legend.frameon": False})

# =============================================================================
#  READING, ALIGNING AND CORRECTING (shared tools)
# =============================================================================
def say(msg=""):
    print(msg, flush=True)

def read_imu(path, tag, clock_offset_h=0.0):
    """Read an AC001 log. Returns the arrival time (epoch seconds, UTC) and the six values (float32 to save memory).

    Each line:  2026 12 16 12:00:00.0141  0  2,4300  44 AC001,C,0.03,0.04,-0.32,0.006,0.000,0.002\\r\\n
    The date and time are the first fields; the message is the LAST field (no spaces inside it).
    The numbers go straight into compact arrays (8 bytes per time, 4 per value) instead of Python lists of floats, which would
    need about 20 times more memory.
    """
    key = "," + tag + ","
    t, v = array("d"), array("f")
    day_cache = {}
    t_start = time.time()
    with open(path, "r", errors="ignore") as fh:
        for line in fh:
            if key not in line:
                continue                                  # header lines, STAT lines, replies ...
            p = line.split()
            fields = p[-1].replace("\\r\\n", "").strip().split(",")
            if len(fields) != 8:
                continue
            try:
                dk = (p[0], p[1], p[2])
                if dk not in day_cache:
                    day_cache[dk] = dt.datetime(int(p[0]), int(p[1]), int(p[2]), tzinfo=UTC).timestamp()
                hh, mm, ss = p[3].split(":")
                tt = day_cache[dk] + int(hh) * 3600 + int(mm) * 60 + float(ss)
                vv = [float(x) for x in fields[2:]]
            except ValueError:
                continue
            t.append(tt)
            v.extend(vv)
    if len(t) == 0:
        sys.exit("No '%s' data lines found in %s" % (tag, path))
    t = np.frombuffer(t, dtype=np.float64) - clock_offset_h * 3600.0
    v = np.frombuffer(v, dtype=np.float32).reshape(-1, 6)
    say("  read %d samples in %.1f s" % (len(t), time.time() - t_start))
    return t, v

def regular_timeline(t):
    """The sensor samples at a steady rate, but the logger stamped each line when it ARRIVED (jittery).
    A straight-line fit of 'sample number -> time' gives a clean timeline. Done per gap-free segment."""
    n = len(t)
    k = np.arange(n)
    cuts = np.nonzero(np.diff(t) > 0.5)[0] + 1            # a gap of half a second or more starts a new segment
    edges = np.concatenate([[0], cuts, [n]])
    out = np.empty(n)
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a < 3:
            out[a:b] = t[a:b]
            continue
        slope, icpt = np.polyfit(k[a:b], t[a:b], 1)
        out[a:b] = icpt + slope * k[a:b]
    fs = 1.0 / np.median(np.diff(out))
    return out, fs, len(cuts)

class NC:
    """A small wrapper so the script works with netCDF4 OR with scipy (NetCDF3 files)."""

    def __init__(self, path):
        self.path = path
        try:
            import netCDF4
            self._d = netCDF4.Dataset(path)
            self._kind = "netcdf4"
        except Exception:
            from scipy.io import netcdf_file
            self._d = netcdf_file(path, mmap=False)
            self._kind = "scipy"

    @property
    def names(self):
        return list(self._d.variables.keys())

    def dims(self, name):
        return tuple(self._d.variables[name].dimensions)

    def dim_len(self, dim):
        d = self._d.dimensions[dim]
        return len(d) if self._kind == "netcdf4" else int(d)

    def units(self, name):
        v = self._d.variables[name]
        u = getattr(v, "units", b"")
        return u.decode() if isinstance(u, bytes) else str(u)

    def get(self, name):
        v = self._d.variables[name]
        x = np.ma.filled(v[:].astype(float), np.nan) if self._kind == "netcdf4" else np.array(v.data, dtype=float)
        x[np.abs(x) > 1e30] = np.nan                        # the fill value of these files is 1e37
        return x

    def var_attr(self, name, attr, default=None):
        v = self._d.variables[name]
        try:
            a = v.getncattr(attr) if self._kind == "netcdf4" else v._attributes.get(attr, default)
        except Exception:
            return default
        return a.decode() if isinstance(a, bytes) else a

    def gattr(self, name, default=None):
        """A global attribute of the file."""
        try:
            a = self._d.getncattr(name) if self._kind == "netcdf4" else self._d._attributes.get(name, default)
        except Exception:
            return default
        return a.decode() if isinstance(a, bytes) else a

    def close(self):
        try:
            self._d.close()
        except Exception:
            pass

def nc_time_origin(nc):
    """Epoch seconds that the file's 'time' variable counts from ('seconds since 2026-12-16 12:00:00')."""
    m = re.search(r"since\s+(\d{4})-(\d{2})-(\d{2})[ T](\d{2}):(\d{2}):(\d{2})", nc.units("time"))
    if not m:
        return float(nc.get("base_time"))
    y, mo, d, h, mi, s = [int(x) for x in m.groups()]
    return dt.datetime(y, mo, d, h, mi, s, tzinfo=UTC).timestamp()

def interval_starts(nc):
    """Start time (epoch seconds) of every 1-second interval in a file, and the interval length.

    IMPORTANT: in these NCAR files the 'time' value is the MIDDLE of the interval (0.5, 1.5, 2.5 ...,
    attribute interval(sec) = 1.0), and the samples inside the interval are spaced evenly from its START, each
    stamped at the middle of its own slot. Treating 'time' as the start would shift the sonic by half a second.
    Source: NCAR EOL "ISFS netCDF file conventions" (Oncley and Witte, 2020), section 7.2."""
    o = nc_time_origin(nc)
    sec = nc.get("time")
    try:
        interval = float(nc.var_attr("time", "interval(sec)", 1.0))
    except (TypeError, ValueError):
        interval = 1.0
    return o + sec - interval / 2.0, interval

def sonic_file_spans(files):
    spans = []
    for f in files:
        nc = NC(f)
        st, interval = interval_starts(nc)
        spans.append((f, st[0], st[-1] + interval))
        nc.close()
    return spans

def sonic_suffixes(nc):
    """All sonics in a file, e.g. '32m_tt' (variables u_32m_tt, v_32m_tt, w_32m_tt)."""
    out = []
    for n in nc.names:
        m = re.match(r"^u_(.+)$", n)
        if m and ("v_" + m.group(1)) in nc.names and ("w_" + m.group(1)) in nc.names:
            out.append(m.group(1))
    return sorted(out)

def load_sonic(spans, suffix, t0, t1):
    """Sonic winds (u east, v north, w up in these 'geographic' files), virtual temperature, on one time axis.
    Samples the sonic flagged as bad (ldiag != 0) or that carry the fill value become NaN."""
    T, U, V, W, TC = [], [], [], [], []
    fs = None
    for f, a, b in spans:
        if b < t0 or a > t1:
            continue                                         # this hour is outside the IMU window: thrown away
        nc = NC(f)
        starts, interval = interval_starts(nc)
        ns = nc.dim_len(nc.dims("u_" + suffix)[1])
        fs = float(ns)
        uvw = [nc.get(c + "_" + suffix) for c in "uvw"]
        tc = nc.get("tc_" + suffix) if ("tc_" + suffix) in nc.names else np.full_like(uvw[0], np.nan)
        if ("ldiag_" + suffix) in nc.names:
            bad = nc.get("ldiag_" + suffix) != 0
            for x in uvw + [tc]:
                x[bad] = np.nan
        nc.close()
        # NCAR/ISFS convention (ISFS netCDF file conventions, section 7.2): sample j is stamped in the MIDDLE of its slot
        T.append((starts[:, None] + (np.arange(ns)[None, :] + 0.5) * (interval / ns)).ravel())
        for lst, x in zip((U, V, W, TC), uvw + [tc]):
            lst.append(x.ravel())
    if not T:
        sys.exit("None of the sonic files overlaps the IMU time window.")
    T = np.concatenate(T)
    sel = (T >= t0) & (T <= t1)
    return T[sel], np.concatenate(U)[sel], np.concatenate(V)[sel], np.concatenate(W)[sel], np.concatenate(TC)[sel], fs

def fill_nan(x):
    """Replace missing values by straight-line interpolation (needed for spectra); returns filled copy + fraction missing."""
    bad = ~np.isfinite(x)
    if not bad.any():
        return x, 0.0
    y = x.copy()
    idx = np.arange(len(x))
    if bad.all():
        return np.zeros_like(x), 1.0
    y[bad] = np.interp(idx[bad], idx[~bad], x[~bad])
    return y, bad.mean()

def rotate_degrees_elsewhere(folder, suffix, exclude):
    """rotate_degrees of u_<suffix> from another NCAR product in the same folder (for example the geographic isfs_qc_tiltcor files), or None."""
    for f in sorted(glob.glob(os.path.join(folder, "isfs_*_hr_*"))):
        if f in exclude or os.path.splitext(f)[1].lower() not in (".nc", ""):
            continue
        try:
            nc = NC(f)
            try:
                val = nc.var_attr("u_" + suffix, "rotate_degrees", None)
            finally:
                nc.close()
            if val is not None:
                return float(val), os.path.basename(f)
        except Exception:
            continue
    return None


def sonic_coordinates(spans):
    """'geographic' or 'instrument', read from the global attributes of the sonic files (None if they do not say)."""
    for f, a, b in spans:
        nc = NC(f)
        try:
            val = str(nc.gattr("wind3d_horiz_coordinates", "") or "").lower()
            desc = str(nc.gattr("dataset_description", "") or "").lower()
            rot = nc.gattr("wind3d_horiz_rotation", None)
        finally:
            nc.close()
        if "geo" in val:
            return "geographic"
        if "inst" in val or "sonic" in val:
            return "instrument"
        if "geographic" in desc:
            return "geographic"
        if "instrument" in desc:
            return "instrument"
        if rot is not None:
            try:
                return "geographic" if int(np.ravel(rot)[0]) else "instrument"
            except (TypeError, ValueError):
                pass
        return None
    return None


def sonic_rotate_degrees(spans, suffix):
    """The sonic's horizontal rotation angle stored in the NetCDF file (attribute rotate_degrees of u_<suffix>), or None."""
    for f, a, b in spans:
        nc = NC(f)
        try:
            val = nc.var_attr("u_" + suffix, "rotate_degrees", None)
        finally:
            nc.close()
        if val is not None:
            try:
                return float(val)
            except (TypeError, ValueError):
                return None
    return None

def imu_on_sonic_grid(t_imu, vals, t_son, fs_son, offset_s):
    """Put the six IMU channels on the sonic's time grid, after removing the timing offset.
    If the sonic samples more slowly than the IMU, the IMU is low-pass filtered first (no aliasing)."""
    fs_imu = 1.0 / np.median(np.diff(t_imu))
    x = vals.copy()
    if fs_son < fs_imu * 0.95:
        sos = signal.butter(4, 0.4 * fs_son, btype="low", fs=fs_imu, output="sos")
        x = signal.sosfiltfilt(sos, x, axis=0)
    ts = t_imu - offset_s                                    # the IMU stamps are 'offset_s' too late
    return np.column_stack([np.interp(t_son, ts, x[:, j]) for j in range(x.shape[1])])

def busiest_chunks(t_imu, vals, fs, chunk_s, n):
    """Start times of the n non-overlapping chunks (chunk_s long) where the IMU records the most 1-10 Hz motion.
    Coupling between the tower and the sonic can only be seen when the tower is actually moving."""
    sos = signal.butter(4, [1.0, min(10.0, 0.45 * fs)], btype="band", fs=fs, output="sos")
    band = signal.sosfiltfilt(sos, vals[:, :3] - vals[:, :3].mean(axis=0), axis=0)
    p = (band ** 2).sum(axis=1)
    k = int(chunk_s * fs)
    nb = len(p) // k
    pw = p[:nb * k].reshape(nb, k).mean(axis=1)
    order = np.argsort(pw)[::-1][:n]
    return [float(t_imu[0] + i * k / fs) for i in sorted(order)]

def phase_slope_delay(x, y, fs, lo, hi, nper, cmin=0.08):
    """Delay of y relative to x from the slope of the cross-spectrum phase over a band where they are coherent.
    Works for either sign of the relationship (the phase is doubled so + and - look the same).
    Returns (delay in seconds, line-fit R2, number of frequency bins used)."""
    f, pxy = signal.csd(x, y, fs=fs, nperseg=nper)
    _, pxx = signal.welch(x, fs=fs, nperseg=nper)
    _, pyy = signal.welch(y, fs=fs, nperseg=nper)
    g2 = np.abs(pxy) ** 2 / (pxx * pyy + 1e-30)
    m = (f >= lo) & (f <= min(hi, 0.45 * fs)) & (g2 >= cmin)
    if m.sum() < 12:
        return np.nan, 0.0, int(m.sum())
    p2 = np.unwrap(2 * np.angle(pxy[m]))
    w = g2[m]
    A = np.column_stack([f[m], np.ones(m.sum())])
    coef = np.linalg.lstsq(A * np.sqrt(w)[:, None], p2 * np.sqrt(w), rcond=None)[0]
    res = p2 - A @ coef
    r2 = 1.0 - np.sum(w * res ** 2) / max(np.sum(w * (p2 - np.average(p2, weights=w)) ** 2), 1e-30)
    return -coef[0] / (4 * np.pi), float(r2), int(m.sum())

def estimate_offset(t_son, imu_vals, t_imu, son, fs, offset_s=0.0, block_min=30, need_r2=True):
    """How late are the IMU's time stamps compared with the sonic's? Measured in many blocks and several
    sonic/IMU pairs; only strongly coherent estimates are kept (the caller takes the median).

    Only pairs and frequencies where the coherence comes from STRUCTURAL VIBRATION are used (1-6 Hz, the
    sonic head moving with the IMU). Slow coherence (below about 0.5 Hz) is mostly the WIND pushing the tower,
    which has a real physical lag and would be mistaken for a clock offset."""
    pairs = [("u", "ay", 1.0, 4.5), ("w", "az", 2.0, 6.0), ("u", "gz", 1.0, 4.5), ("w", "gy", 2.0, 6.0)]
    est = []
    nb = int(block_min * 60 * fs)
    nper = int(2 ** np.floor(np.log2(min(2048, nb // 4))))
    g = imu_on_sonic_grid(t_imu, imu_vals, t_son, fs, offset_s)
    for s in range(0, len(t_son) - nb // 2, nb):
        sl = slice(s, s + nb)
        for c, ch, lo, hi in pairs:
            d, r2, nbins = phase_slope_delay(son[c][sl], g[sl, IMU_CH.index(ch)], fs, lo, hi, nper)
            # (after a good alignment the phase is flat, so the straight-line R2 is meaningless: need_r2=False for that check)
            if np.isfinite(d) and nbins >= 40 and (r2 >= 0.9 or not need_r2) and abs(d) < 3.0:
                est.append((s / fs, c, ch, d + offset_s, nbins))
    return est

def welch_nper(fs):
    return int(2 ** np.round(np.log2(68 * fs)))

def coherence_table(son, imu, fs):
    nper = welch_nper(fs)
    out = {}
    for c in "uvw":
        for ch in IMU_CH:
            f, g2 = signal.coherence(signal.detrend(son[c]), signal.detrend(imu[:, IMU_CH.index(ch)]), fs=fs, nperseg=nper)
            out[(c, ch)] = (f, g2)
    return out

def platform_guard(imu, fs, shock_z, use_gate, gate_s=30.0, dilate_s=1.0):
    """Two safeguards that look ONLY at the IMU (never at the sonic), so they cannot flatter the result.

    1. SHOCKS: now and then the IMU records a violent jolt (a knock, a loose mount) that the sonic does not
       share. A correction built from the IMU would paste that jolt into the sonic. Moments where the 1-10 Hz
       acceleration is more than shock_z robust standard deviations above normal are flagged, widened by
       dilate_s seconds, and the correction is switched off there (it is also left out of the learning).
    2. NOISE GATE: when the tower is almost still, the IMU signal is mostly its own electronic noise and
       correcting with it would ADD noise to the sonic. The correction is faded out in proportion to how close
       the local IMU motion (30 s average) is to the IMU's noise floor (its quietest 5%).
    Returns the weight (0..1) to multiply the correction with, the shock flag, and the IMU band magnitude."""
    sos = signal.butter(4, [1.0, min(10.0, 0.45 * fs)], btype="band", fs=fs, output="sos")
    band = signal.sosfiltfilt(sos, imu[:, :3] - imu[:, :3].mean(axis=0), axis=0)
    mag = np.sqrt((band ** 2).sum(axis=1))
    med = np.median(mag)
    mad = 1.4826 * np.median(np.abs(mag - med)) + 1e-12
    z = (mag - med) / mad
    n = len(mag)
    if shock_z and shock_z > 0:
        k = int(2 * dilate_s * fs) + 1
        flag = np.convolve((z > shock_z).astype(float), np.ones(k), "same") > 0
        hw = np.hanning(max(int(0.5 * fs), 3))
        w_shock = 1.0 - np.clip(np.convolve(flag.astype(float), hw / hw.sum(), "same"), 0, 1)
    else:
        flag = np.zeros(n, bool)
        w_shock = np.ones(n)
    gate = np.ones(n)
    floor = 0.0
    if use_gate:
        p = np.convolve(mag ** 2, np.ones(int(gate_s * fs)) / int(gate_s * fs), "same")
        floor = float(np.percentile(p, 5))
        gate = np.clip(1.0 - floor / np.maximum(p, 1e-12), 0, 1)
    return w_shock * gate, flag, mag, z, floor

def band_variance(x, fs, lo, hi):
    f, p = signal.welch(signal.detrend(x), fs=fs, nperseg=welch_nper(fs))
    m = (f >= lo) & (f < hi)
    integrate = getattr(np, "trapezoid", None) or np.trapz          # numpy 2 renamed trapz to trapezoid
    return float(integrate(p[m], f[m])) if m.sum() > 1 else np.nan

def to_geographic(v, heading_deg):
    """IMU axes (x forward, y LEFT, z up) -> east, north, up, when the IMU's +x axis points at compass bearing
    heading_deg (clockwise from north)."""
    s_, c_ = np.sin(np.radians(heading_deg)), np.cos(np.radians(heading_deg))
    return v[:, 0] * s_ - v[:, 1] * c_, v[:, 0] * c_ + v[:, 1] * s_, v[:, 2]

def boom_first_mode_ratio(boom_len, imu_from_tower):
    """How much farther the sonic centre moves than the IMU in the first bending mode of a UNIFORM cantilever
    clamped at the tower face. boom_len = clamp face to sonic centre, imu_from_tower = clamp face to the IMU.
    A simple textbook model: a limit on how much a flexing boom can amplify the motion, not a prediction for
    your exact structure (the real boom and the sonic's own arm have different stiffness)."""
    bl, sg = 1.8751, 0.7341
    phi = lambda xi: np.cosh(bl * xi) - np.cos(bl * xi) - sg * (np.sinh(bl * xi) - np.sin(bl * xi))
    xi = min(max(imu_from_tower / boom_len, 0.05), 1.0)
    return float(phi(1.0) / phi(xi))

def parse_length(text):
    """'1.5m', '8in', '21 in', '30cm', '12mm' or a bare number (metres) -> metres."""
    m = re.match(r"^\s*([0-9]*\.?[0-9]+)\s*(m|cm|mm|in)?\s*$", str(text).lower())
    if not m:
        sys.exit("Cannot read the length '%s' (use for example 1.5m, 8in, 21in)" % text)
    return float(m.group(1)) * {"m": 1.0, "cm": 0.01, "mm": 0.001, "in": 0.0254, None: 1.0}[m.group(2)]

def hour_blocks(n, fs, block_min):
    blk = int(block_min * 60 * fs)
    nb = n // blk
    rest = n - nb * blk
    blocks = [slice(i * blk, (i + 1) * blk) for i in range(nb)]
    if rest >= 10 * 60 * fs or not blocks:
        blocks.append(slice(nb * blk, n))
    elif rest > 0:
        blocks[-1] = slice(blocks[-1].start, n)               # fold a short remainder into the last block
    if len(blocks) < 2:                                      # need at least two blocks to cross-validate
        h = n // 2
        blocks = [slice(0, h), slice(h, n)]
    return blocks

def integrate_hp(A, fs, hp_hz):
    """Integrate acceleration once, keeping only motion faster than hp_hz (slower motion cannot be told apart from a tiny constant error
    in an accelerometer and would drift without limit). Done with an FFT; the record is padded to a fast FFT length."""
    n = len(A)
    N = sfft.next_fast_len(n, real=True)
    f = sfft.rfftfreq(N, 1.0 / fs)
    H = np.zeros(len(f), complex)
    keep = f >= hp_hz
    H[keep] = 1.0 / (1j * 2 * np.pi * f[keep])
    del keep, f
    out = np.empty((n, A.shape[1]))
    for k in range(A.shape[1]):
        x = np.zeros(N)
        x[:n] = A[:, k] - A[:, k].mean()
        out[:, k] = sfft.irfft(sfft.rfft(x) * H, N)[:n]
        del x
    return out


def physical_analysis(son, imu, fs, lever, heading, hp, source="", coords="geographic"):
    """Rigid-body check. If the sonic is carried by a rigid bracket, the wind it measures is wrong by minus the
    velocity of its measuring volume:
        true wind = measured wind + v_platform,   v_platform = v_IMU + (rotation rate x lever arm).
    v_IMU is the integrated IMU acceleration. 'lever' is the vector from the IMU to the sonic's measuring
    volume in the IMU axes. No fitting is involved apart from the (optional) heading."""
    A, G = imu[:, :3], imu[:, 3:]
    V = integrate_hp(A, fs, hp)
    Vs = V + np.cross(G - G.mean(axis=0), lever)
    del V
    res = {"lever": lever, "hp": hp, "coords": coords}
    if heading is None and coords == "geographic":           # no compass bearing given: find the one that fits best
        sos16 = signal.butter(4, [1.0, min(6.0, 0.45 * fs)], btype="band", fs=fs, output="sos")
        Sb = {c: signal.sosfiltfilt(sos16, son[c]) for c in "uvw"}
        Vb = signal.sosfiltfilt(sos16, Vs, axis=0)
        scan = []
        for psi in range(0, 360, 5):
            e, n_, up = to_geographic(Vb, psi)
            scan.append((np.var(Sb["u"] + e) / np.var(Sb["u"]) + np.var(Sb["v"] + n_) / np.var(Sb["v"]), psi))
        best = min(scan)
        heading = float(best[1])
        res["heading_estimated"] = True
        res["heading_spread"] = float(max(x[0] for x in scan) - best[0]) / 2 * 100        # best-to-worst spread, percent of variance
        del Sb, Vb
    else:
        res["heading_estimated"] = False
        res["heading_spread"] = np.nan
    res["heading"] = heading
    res["heading_source"] = "estimated from the data, not determined" if res["heading_estimated"] else (source or "given")
    if coords == "instrument":                               # the sonic's own axes: fixed by the mounting (IMU x = -u, y = -v, z = +w)
        e, n_, up = IMU_TO_SONIC[0] * Vs[:, 0], IMU_TO_SONIC[1] * Vs[:, 1], IMU_TO_SONIC[2] * Vs[:, 2]
    else:
        e, n_, up = to_geographic(Vs, heading)
    vplat = {"u": e, "v": n_, "w": up}
    del Vs
    res["rows"] = []
    for lo, hi in PHYS_BANDS:
        hi = min(hi, 0.45 * fs)
        sos = signal.butter(4, [lo, hi], btype="band", fs=fs, output="sos")
        sb = {c: signal.sosfiltfilt(sos, son[c]) for c in "uvw"}
        vb = {c: signal.sosfiltfilt(sos, vplat[c]) for c in "uvw"}
        rs = {c: float(np.std(sb[c])) for c in "uvw"}
        rp = {c: float(np.std(vb[c])) for c in "uvw"}
        share = {c: 100 * rp[c] ** 2 / rs[c] ** 2 for c in "uvw"}
        chg_p = {c: 100 * (np.var(sb[c] + vb[c]) / np.var(sb[c]) - 1) for c in "uvw"}
        chg_m = {c: 100 * (np.var(sb[c] - vb[c]) / np.var(sb[c]) - 1) for c in "uvw"}
        res["rows"].append((lo, hi, rs, rp, share, chg_p, chg_m))
        del sb, vb
    res["corrected"] = {c: son[c] + vplat[c] for c in "uvw"}
    res["vplat"] = vplat
    # the same comparison in the table bands, for the plot
    res["band_change"] = []
    for lo, hi in [b for b in BANDS if b[0] < 0.45 * fs]:
        res["band_change"].append((lo, hi, {c: 100 * (band_variance(res["corrected"][c], fs, lo, hi) / band_variance(son[c], fs, lo, hi) - 1) for c in "uvw"}))
    return res

def apply_transfer(X, f_tab, H, mask, fs):
    """The part of the sonic signal predicted by the IMU channels X, using the transfer function H."""
    n = len(X)
    f = np.fft.rfftfreq(n, 1.0 / fs)
    fx = np.fft.rfft(signal.detrend(X, axis=0) * signal.windows.tukey(n, 0.02)[:, None], axis=0)
    Hi = np.column_stack([np.interp(f, f_tab, H[:, j].real) + 1j * np.interp(f, f_tab, H[:, j].imag) for j in range(X.shape[1])])
    Mi = np.interp(f, f_tab, mask.astype(float))
    return np.fft.irfft(np.sum(fx * Hi, axis=1) * Mi, n)


def loo_correction(son, imu, fs, blocks, f_min, coh_min, weight, bad):
    """DATA-LEARNED correction (a diagnostic), leave-one-block-out. For every frequency, find the filter that best predicts each sonic
    component from the six IMU channels, learned on all the OTHER blocks and applied to the block that was left out.
    Fast version: the spectral sums are computed once per block; 'all blocks but one' is then (total - that block)."""
    nper = welch_nper(fs)
    step = nper // 2
    nf = nper // 2 + 1
    win = np.hanning(nper)
    Xs = imu / imu.std(axis=0)
    m = Xs.shape[1]
    comps = "uvw"
    nb = len(blocks)
    Sxx = np.zeros((nb, nf, m, m), complex)
    Sxy = {c: np.zeros((nb, nf, m), complex) for c in comps}
    Syy = {c: np.zeros((nb, nf)) for c in comps}
    cnt = np.zeros(nb)
    for k, b in enumerate(blocks):
        starts = [s for s in range(b.start, b.stop - nper + 1, step) if not bad[s:s + nper].any()]     # leave IMU jolts out of the learning
        for part in np.array_split(np.array(starts, dtype=int), max(1, len(starts) // 24 + 1)):
            if len(part) == 0:
                continue
            idx = part[:, None] + np.arange(nper)[None, :]
            fx = np.fft.rfft(signal.detrend(Xs[idx], axis=1) * win[None, :, None], axis=1)
            Sxx[k] += np.einsum("sfi,sfj->fij", np.conj(fx), fx)
            for c in comps:
                fy = np.fft.rfft(signal.detrend(son[c][idx], axis=1) * win[None, :], axis=1)
                Sxy[c][k] += np.einsum("sfi,sf->fi", np.conj(fx), fy)
                Syy[c][k] += (np.abs(fy) ** 2).sum(axis=0)
            cnt[k] += len(part)
    f_tab = np.fft.rfftfreq(nper, 1.0 / fs)
    tot_xx, tot_cnt = Sxx.sum(axis=0), cnt.sum()
    corrected = {c: son[c].copy() for c in comps}
    for c in comps:
        tot_xy, tot_yy = Sxy[c].sum(axis=0), Syy[c].sum(axis=0)
        for k, b in enumerate(blocks):
            n_tr = tot_cnt - cnt[k]
            if n_tr <= 0:
                continue
            sxx = (tot_xx - Sxx[k]) / n_tr
            sxy = (tot_xy - Sxy[c][k]) / n_tr
            syy = (tot_yy - Syy[c][k]) / n_tr
            lam = 1e-3 * np.trace(sxx, axis1=1, axis2=2).real[:, None, None] / m
            H = np.linalg.solve(sxx + lam * np.eye(m)[None], sxy[:, :, None])[:, :, 0]
            g2 = np.clip(np.real(np.einsum("fi,fi->f", np.conj(sxy), H)) / np.maximum(syy, 1e-30), 0, 1)
            mask = (g2 >= coh_min) & (f_tab >= f_min)
            corrected[c][b] = son[c][b] - apply_transfer(Xs[b], f_tab, H, mask, fs) * weight[b]
    return corrected


# =============================================================================
#  PREPARE: load, align, correct
# =============================================================================
def clock(t, fmt="%H:%M"):
    return dt.datetime.fromtimestamp(t, UTC).strftime(fmt)

def logbin(f, y, lo, hi, nb=45):
    """Average y in logarithmically spaced frequency bins (so a log-log plot is not one dense smear)."""
    edges = np.logspace(np.log10(lo), np.log10(hi), nb + 1)
    fc, yc = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (f >= a) & (f < b)
        if m.any():
            fc.append(np.sqrt(a * b))
            yc.append(np.mean(y[m]))
    return np.array(fc), np.array(yc)

def choose_sonic(use, suffixes, t_imu, vals, fs_imu, t0, t1):
    scores = []
    span = t1 - t0
    chunk = min(1200.0, span / 3)
    starts = busiest_chunks(t_imu, vals, fs_imu, chunk, 3)
    for suf in suffixes:
        acc = {}
        for a in starts:
            ts, u, v, w, tc, fs = load_sonic(use, suf, a, a + chunk)
            g = imu_on_sonic_grid(t_imu, vals, ts, fs, 0.0)
            nper = int(2 ** np.floor(np.log2(min(welch_nper(fs), len(ts) // 6))))
            for c, x in zip("uvw", (u, v, w)):
                x, _ = fill_nan(x)
                for j in range(6):
                    f, g2 = signal.coherence(signal.detrend(x), signal.detrend(g[:, j]), fs=fs, nperseg=nper)
                    m = (f >= 0.3) & (f <= min(10, 0.45 * fs))
                    acc.setdefault((c, j), []).append(float(g2[m].mean()))
        scores.append((max(float(np.mean(v_)) for v_ in acc.values()) - 1.0 / max(1, int(2 * chunk * fs / nper)), suf))
    return max(scores)[1], scores

def offset_candidates(ts, vals, t_imu, son, fs, block_min=30):
    """Every timing estimate, kept or rejected (for the appendix figure)."""
    pairs = [("u", "ay", 1.0, 4.5), ("w", "az", 2.0, 6.0), ("u", "gz", 1.0, 4.5), ("w", "gy", 2.0, 6.0)]
    nb = int(block_min * 60 * fs)
    nper = int(2 ** np.floor(np.log2(min(2048, nb // 4))))
    g = imu_on_sonic_grid(t_imu, vals, ts, fs, 0.0)
    out = []
    for s in range(0, len(ts) - nb // 2, nb):
        sl = slice(s, s + nb)
        for c, ch, lo, hi in pairs:
            d, r2, nbins = phase_slope_delay(son[c][sl], g[sl, IMU_CH.index(ch)], fs, lo, hi, nper)
            ok = bool(np.isfinite(d) and nbins >= 40 and r2 >= 0.9 and abs(d) < 3.0)
            out.append({"t": ts[s], "pair": "%s-%s" % (c, ch), "delay": float(d) if np.isfinite(d) else np.nan, "bins": nbins, "r2": r2, "ok": ok})
    return out

def find_sonic_files(folder, pattern=None):
    """The sonic NetCDF files in a folder. With no pattern, NCAR's hourly high-rate files are found by name, whatever the product:
    isfs_instrument_hr_20261217_000000.nc, isfs_qc_tiltcor_hr_20261217_00.nc ... (with or without the .nc). If the folder holds more
    than one product the one with the most files is used (the instrument-coordinate one if they tie), and the others are named,
    so a folder of both cannot be mixed up."""
    if pattern:
        return sorted(glob.glob(os.path.join(folder, pattern)))
    cands = [f for f in glob.glob(os.path.join(folder, "isfs_*_hr_*")) if os.path.splitext(f)[1].lower() in (".nc", "")]
    groups = {}
    for f in sorted(cands):
        m = re.match(r"isfs_(.+?)_hr_", os.path.basename(f))
        groups.setdefault(m.group(1) if m else "other", []).append(f)
    if not groups:
        return []
    if len(groups) > 1:
        pick = max(groups, key=lambda g: (len(groups[g]), g == "instrument"))      # the product with the most files; the instrument one if they tie
        say("  the folder has several sonic products (%s); using '%s'. To use another, give --sonic-pattern, for example \"isfs_qc_tiltcor_hr_*.nc\"."
            % (", ".join("%s: %d files" % (g, len(v)) for g, v in sorted(groups.items())), pick))
        return groups[pick]
    return next(iter(groups.values()))


def list_imu_files(items):
    """--imu may be one file, several files, a wildcard, or a folder of AC001*.txt files."""
    files = []
    for a in items:
        if os.path.isdir(a):
            files += sorted(glob.glob(os.path.join(a, "AC001*.txt")) or glob.glob(os.path.join(a, "*.txt")))
        elif any(ch in a for ch in "*?["):
            files += sorted(glob.glob(a))
        else:
            files.append(a)
    files = [f for f in files if os.path.isfile(f)]
    if not files:
        sys.exit("No IMU text file found for --imu %s" % items)
    return files


def prepare(args, imu_files, sonic_files):
    say("Reading the IMU (%d file%s) ..." % (len(imu_files), "" if len(imu_files) == 1 else "s"))
    T, V = [], []
    for f in imu_files:
        t, v = read_imu(f, args.profile, args.imu_clock_hours)
        T.append(t)
        V.append(v)
    order = np.argsort([t[0] for t in T])
    t_arr = np.concatenate([T[i] for i in order])
    vals = np.concatenate([V[i] for i in order])
    del T, V
    t_imu, fs_imu, ngap = regular_timeline(t_arr)
    del t_arr
    t0, t1 = t_imu[0], t_imu[-1]
    say("  %s to %s UTC (%.2f h), %.4f samples/s, %d gaps" % (clock(t0, "%Y-%m-%d %H:%M:%S"), clock(t1, "%H:%M:%S"), (t1 - t0) / 3600, fs_imu, ngap))
    spans = sonic_file_spans(sonic_files)
    use = [s for s in spans if not (s[2] < t0 or s[1] > t1)]
    if not use:
        sys.exit("No sonic file overlaps the IMU time span.")
    say("  %d of %d sonic files overlap the IMU record" % (len(use), len(spans)))
    found = sonic_coordinates(use)
    if args.coords == "auto":
        coords = found
        if coords is None:
            sys.exit("The sonic files do not say whether their winds are in geographic or instrument coordinates. Give --coords geographic or --coords instrument.")
    else:
        coords = args.coords
        if found and found != coords:
            say("  WARNING: the sonic files say their winds are in %s coordinates, but --coords %s was given" % (found, coords))
    say("  the sonic winds are in %s coordinates" % coords)
    nc0 = NC(use[0][0])
    suffixes = sonic_suffixes(nc0)
    nc0.close()
    if args.sonic == "auto":
        say("Finding the sonic the IMU is attached to ...")
        suffix, scores = choose_sonic(use, suffixes, t_imu, vals, fs_imu, t0, t1)
        say("  -> %s   (scores: %s)" % (suffix, ", ".join("%s %.3f" % (s, c) for c, s in sorted(scores, reverse=True))))
    else:
        suffix, scores = args.sonic, []
    if suffix not in suffixes:
        sys.exit("Sonic '%s' not found. Available: %s" % (suffix, ", ".join(suffixes)))
    edge = 0.1                                                  # s: keep the sonic samples within 0.1 s of the IMU record, so a record that starts a few ms
    ts, u, v, w, tc, fs = load_sonic(use, suffix, t0 - edge, t1 + edge)   # after midnight does not lose its first sample (and so a whole window)
    lo, hi = max(t0 - edge, ts[0]), min(t1 + edge, ts[-1])
    sel = (ts >= lo) & (ts <= hi)
    ts, u, v, w, tc = ts[sel], u[sel], v[sel], w[sel], tc[sel]
    ok_mask = np.isfinite(u) & np.isfinite(v) & np.isfinite(w)
    son = {c: fill_nan(x)[0] for c, x in zip("uvw", (u, v, w))}
    tcf = fill_nan(tc)[0] if np.isfinite(tc).any() else np.zeros_like(u)
    del u, v, w, tc

    say("Measuring the timing offset ...")
    est = estimate_offset(ts, vals, t_imu, son, fs)
    if args.imu_offset_s is not None:
        offset = args.imu_offset_s
    elif len(est) >= 3:
        offset = float(np.median([e[3] for e in est]))
    else:
        offset = 0.0
        say("  (too little coherent signal to measure it: using 0 ms)")
    cand = offset_candidates(ts, vals, t_imu, son, fs)
    imu = imu_on_sonic_grid(t_imu, vals, ts, fs, offset)
    del vals

    say("Physical (rigid-body) correction ...")
    lever = np.array(args.lever_arm, float) * (0.0254 if args.lever_arm_units == "in" else 1.0)
    hs = str(args.heading).lower().replace(" ", "")
    heading, source = None, ""
    rot_deg = sonic_rotate_degrees(use, suffix)
    rot_src = "rotate_degrees in the sonic file"
    if rot_deg is None and coords == "instrument":                 # an instrument-coordinate file may not carry it: look at NCAR's other product in the folder
        other = rotate_degrees_elsewhere(args.sonic_dir, suffix, set(sonic_files))
        if other:
            rot_deg, rot_src = other[0], "rotate_degrees in " + other[1]
    if hs.startswith("file"):
        off = float(hs[4:]) if len(hs) > 4 else 0.0
        if rot_deg is None:
            rot_deg, rot_src = VAZ_FALLBACK, "built-in installation value (NCAR's angle for this sonic)"
        heading = (rot_deg + off) % 360.0
        source = "%s = %.0f%s" % (rot_src, rot_deg, "" if coords == "instrument" else (", minus 90" if off == -90 else (", %+g" % off if off else "")))
    elif hs != "auto":
        heading, source = float(hs), "given"
    elif coords == "instrument":
        heading, source = (VAZ_FALLBACK - 90.0) % 360.0, "built-in installation value"
    if coords == "instrument":
        say("  instrument coordinates: IMU x = -u, y = -v, z = +w, fixed by the mounting; the correction needs no heading.")
        say("  wind directions use Vaz = %.0f deg to give compass bearings (%s)" % ((heading + 90.0) % 360.0, source))
    elif hs.startswith("file") and sonic_rotate_degrees(use, suffix) is None:
        say("  (the sonic file has no rotate_degrees: using the built-in %.0f)" % VAZ_FALLBACK)
    phys = physical_analysis(son, imu, fs, lever, heading, args.phys_hp, source, coords)
    phys.pop("vplat", None)
    vaz = (phys["heading"] + 90.0) % 360.0                    # NCAR's rotation angle: instrument -> geographic (Vaz = bearing of +v)

    say("Data-learned correction (a diagnostic), leave-one-block-out ...")
    weight, shock, imu_mag, imu_z, floor = platform_guard(imu, fs, 25.0, True)
    blocks = hour_blocks(len(ts), fs, 60.0)
    corr = loo_correction(son, imu, fs, blocks, 0.5, 0.03, weight, shock)

    boom = None
    if args.boom:
        total, clamped, tip2c = [parse_length(x) for x in args.boom]
        Lc = total - clamped + tip2c
        x_imu = max(Lc - abs(lever[0]), 0.05)
        boom = {"total": total, "clamped": clamped, "tip_to_centre": tip2c, "clamp_to_centre": Lc, "imu_from_clamp": x_imu,
                "amplification": boom_first_mode_ratio(Lc, x_imu)}
    return dict(ts=ts, fs=fs, son=son, tc=tcf, ok=ok_mask, imu=imu, imu_mag=imu_mag, offset=offset, est=est, cand=cand, phys=phys,
                corr=corr, blocks=blocks, suffix=suffix, lever=lever, rot_deg=rot_deg, boom=boom, shock=shock, t_imu=t_imu, fs_imu=fs_imu,
                heading=phys["heading"], coords=coords, vaz=vaz)


# =============================================================================
#  WINDOWS: 30-minute turbulence statistics (the usual eddy-covariance averaging period)
# =============================================================================
def rotate_to_wind(u, v):
    """Turn the horizontal axes so that u points along the mean wind (mean v = 0). Returns along, across, mean speed, 'from' direction."""
    mu, mv = np.mean(u), np.mean(v)
    th = np.arctan2(mv, mu)
    along = u * np.cos(th) + v * np.sin(th)
    across = -u * np.sin(th) + v * np.cos(th)
    return along, across, float(np.hypot(mu, mv)), float((np.degrees(np.arctan2(-mu, -mv)) + 360) % 360), th

def cospec(x, y, fs, nper):
    f, p = signal.csd(x, y, fs=fs, nperseg=nper, detrend="linear", window="hann")
    return f, p.real

def window_analysis(D, args):
    fs = D["fs"]
    nw = int(args.window_min * 60 * fs)
    nper = int(2 ** np.round(np.log2(min(16384, nw // 6))))
    variants = {"raw": D["son"], "phys": D["phys"]["corrected"], "stat": D["corr"]}
    rows, cos, spec = [], {k: [] for k in variants}, []
    for s in range(0, len(D["ts"]) - nw + 1, nw):
        sl = slice(s, s + nw)
        if D["ok"][sl].mean() < 0.95:
            continue
        al, cr, U, dirf, th = rotate_to_wind(D["son"]["u"][sl], D["son"]["v"][sl])
        if D.get("coords") == "instrument":
            dirf = (dirf + D["vaz"]) % 360.0                    # NCAR: Dirgeo = Dirinst + Vaz
        r = {"start": float(D["ts"][s]), "U": U, "dir_from": dirf, "sl": (s, s + nw), "th": th}
        calm = ~D["shock"][sl]                                  # leave out the violent jolts (flagged earlier): they are not tower motion
        r["imu_rms_ms2"] = float(np.sqrt(np.mean(D["imu_mag"][sl][calm] ** 2)))
        for k, d in variants.items():
            u, v, w = d["u"][sl], d["v"][sl], d["w"][sl]
            ua = u * np.cos(th) + v * np.sin(th)
            va = -u * np.sin(th) + v * np.cos(th)
            ua, va, wa = ua - ua.mean(), va - va.mean(), w - w.mean()
            r[k + "_uw"], r[k + "_vw"] = float(np.mean(ua * wa)), float(np.mean(va * wa))
            r[k + "_ustar"] = float((r[k + "_uw"] ** 2 + r[k + "_vw"] ** 2) ** 0.25)
            r[k + "_tke"] = float(0.5 * (ua.var() + va.var() + wa.var()))
            r[k + "_wtc"] = float(np.mean(wa * (D["tc"][sl] - D["tc"][sl].mean())))
            f, co = cospec(ua, wa, fs, nper)
            cos[k].append(co)
        ua = D["son"]["u"][sl] * np.cos(th) + D["son"]["v"][sl] * np.sin(th)
        va = -D["son"]["u"][sl] * np.sin(th) + D["son"]["v"][sl] * np.cos(th)
        sp = {}
        for name, x in (("u", ua), ("v", va), ("w", D["son"]["w"][sl])):
            f, p = signal.welch(x, fs=fs, nperseg=4096, detrend="linear")
            sp[name] = p
        for tag, dd in (("phys", D["phys"]["corrected"]), ("stat", D["corr"])):                  # the same spectra AFTER the two corrections
            uc, vc, wc = dd["u"][sl], dd["v"][sl], dd["w"][sl]
            for name, x in (("u", uc * np.cos(th) + vc * np.sin(th)), ("v", -uc * np.sin(th) + vc * np.cos(th)), ("w", wc)):
                f, p = signal.welch(x, fs=fs, nperseg=4096, detrend="linear")
                sp[name + "_" + tag] = p
        for j, ch in enumerate(("ax", "ay", "az")):
            f, p = signal.welch(D["imu"][sl, j], fs=fs, nperseg=4096, detrend="linear")
            sp[ch] = p
        spec.append(sp)
        rows.append(r)
    fco = np.fft.rfftfreq(nper, 1 / fs)
    fsp = np.fft.rfftfreq(4096, 1 / fs)
    return rows, {k: np.array(v) for k, v in cos.items()}, fco, spec, fsp

# =============================================================================
#  FIGURES
# =============================================================================
def fig1_reynolds(D, rows, out, args):
    """What is turbulence and what is a flux?  Reynolds decomposition on a real 3-minute stretch."""
    fs = D["fs"]
    r = max(rows, key=lambda q: q["U"])
    s0, s1 = r["sl"]
    th = r["th"]
    u = D["son"]["u"][s0:s1] * np.cos(th) + D["son"]["v"][s0:s1] * np.sin(th)
    w = D["son"]["w"][s0:s1]
    ubar, wbar = u.mean(), w.mean()
    sl = slice(int(10 * 60 * fs), int(13 * 60 * fs))
    t = (np.arange(s0, s1)[sl] - s0) / fs - 10 * 60
    up, wp = u[sl] - ubar, w[sl] - wbar
    prod = up * wp
    flux = float(np.mean((u - ubar) * (w - wbar)))
    flux3 = float(np.mean(prod))
    fig, axs = plt.subplots(3, 1, figsize=(11, 9), sharex=True)
    axs[0].plot(t, u[sl], color=COL["u"], lw=0.7)
    axs[0].axhline(ubar, color="k", lw=1.4)
    axs[0].text(0.99, 0.95, "mean wind  ū = %.1f m/s   (the slow part: the weather)" % ubar, transform=axs[0].transAxes, ha="right", va="top", fontsize=10,
                bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    axs[0].set_ylabel("along-wind speed u  (m/s)")
    axs[0].set_title("1.  Split the signal:  u(t) = ū + u′(t).   The wiggle u′ around the mean is the turbulence")
    axs[1].plot(t, w[sl], color=COL["w"], lw=0.7)
    axs[1].axhline(wbar, color="k", lw=1.4)
    axs[1].set_ylabel("vertical speed w  (m/s)")
    axs[1].set_title("2.  Same for the vertical wind.   w′ > 0 means air moving up, w′ < 0 means air moving down")
    axs[2].plot(t, prod, color="0.6", lw=0.5, label="u′ × w′ at every instant")
    k = int(5 * fs)
    run = np.convolve(prod, np.ones(k) / k, "same")
    axs[2].plot(t, run, color="k", lw=1.4, label="5-second average")
    axs[2].axhline(flux, color=COL["phys"], lw=2.2, label="average over the whole half hour = %.2f m²/s²  (the momentum flux)" % flux)
    axs[2].axhline(0, color="0.3", lw=0.6)
    axs[2].set_ylabel("u′ × w′  (m²/s²)")
    axs[2].set_xlabel("seconds into this 3-minute stretch (taken from the strongest-wind half hour, starting %s UTC)" % clock(r["start"]))
    axs[2].set_title("3.  Multiply them and average.   Gusts (u′>0) usually arrive with downdrafts (w′<0), so the product leans negative")
    axs[2].legend(loc="lower left", fontsize=9)
    axs[2].text(0.99, 0.05, "these 3 minutes alone average %+.2f:\nflux needs a long average (30 min is standard)" % flux3, transform=axs[2].transAxes,
                ha="right", va="bottom", fontsize=9, bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    ustar = (r["raw_uw"] ** 2 + r["raw_vw"] ** 2) ** 0.25
    fig.suptitle("Figure 1.  Turbulence and the 'flux': average the product of the wiggles\n"
                 "Friction velocity u* = (u′w′² + v′w′²)^¼ = %.2f m/s in this half hour" % ustar, fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(out, "fig1_reynolds_decomposition.png"))
    plt.close(fig)
    return {"example_window_start": clock(r["start"]), "example_ubar": float(ubar), "example_uw": flux, "example_uw_3min": flux3, "example_ustar": float(ustar)}

def fig2_conditions(D, rows, out):
    ts = D["ts"]
    t = np.array([r["start"] + (r["sl"][1] - r["sl"][0]) / D["fs"] / 2 for r in rows])
    tt = [dt.datetime.fromtimestamp(x, UTC) for x in t]
    U = np.array([r["U"] for r in rows])
    dirf = np.array([r["dir_from"] for r in rows])
    imu = np.array([r["imu_rms_ms2"] for r in rows])
    # 1-minute wind speed for texture
    fs = D["fs"]
    nm = int(60 * fs)
    n = len(ts) // nm * nm
    um = D["son"]["u"][:n].reshape(-1, nm).mean(axis=1)
    vm = D["son"]["v"][:n].reshape(-1, nm).mean(axis=1)
    tm = [dt.datetime.fromtimestamp(ts[i * nm + nm // 2], UTC) for i in range(n // nm)]
    fig, axs = plt.subplots(3, 1, figsize=(11, 8.5), sharex=True)
    axs[0].plot(tm, np.hypot(um, vm), color="0.7", lw=1, label="1-minute average")
    axs[0].plot(tt, U, "o-", color=COL["u"], lw=2, label="30-minute average")
    axs[0].set_ylabel("wind speed (m/s)")
    axs[0].legend(loc="upper left")
    axs[0].set_title("Wind speed at 32 m")
    axs[1].plot(tt, dirf, "o-", color="0.25")
    axs[1].set_ylabel("wind from (° from north)")
    axs[1].set_ylim(0, 360)
    axs[1].set_yticks([0, 90, 180, 270, 360])
    axs[1].set_yticklabels(["N 0", "E 90", "S 180", "W 270", "N 360"])
    axs[1].set_title("Wind direction (where the wind blows FROM)")
    axs[2].plot(tt, 1000 * imu, "o-", color=COL["imu"], lw=2)
    axs[2].set_ylabel("IMU shaking (mm/s²)")
    r_ = np.corrcoef(U, imu)[0, 1]
    axs[2].set_title("How hard the sensor mount shakes (RMS acceleration, 1 to 10 Hz, violent jolts left out).   Correlation with wind speed: r = %.2f" % r_)
    axs[2].set_xlabel("time of day (UTC)")
    axs[2].xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%H:%M"))
    fig.suptitle("Figure 2.  Conditions: stronger wind, more shaking", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(out, "fig2_conditions.png"))
    plt.close(fig)
    return {"wind_speed_range": [float(U.min()), float(U.max())], "imu_wind_corr": float(r_), "imu_rms_range_mms2": [1000 * float(imu.min()), 1000 * float(imu.max())]}

def fig3_spectra(D, rows, spec, fsp, out, args):
    order = np.argsort([r["U"] for r in rows])[::-1]
    nstrong = max(2, int(round(0.4 * len(rows))))
    idx = order[:nstrong]
    P = {k: np.mean([spec[i][k] for i in idx], axis=0) for k in spec[0]}
    Uavg = float(np.mean([rows[i]["U"] for i in idx]))
    f = fsp[1:]
    # the IMU resonances: the strongest spectral peak of each axis between 0.3 and 10 Hz
    peaks = {}
    for ch in ("ax", "ay", "az"):
        m = (f >= 0.3) & (f <= 10)
        peaks[ch] = float(f[m][np.argmax(P[ch][1:][m])])
    icol = {"ax": "#8e44ad", "ay": "#e67e22", "az": "#16a085"}
    fig, axs = plt.subplots(2, 1, figsize=(11, 9.5), sharex=True, gridspec_kw={"height_ratios": [1.5, 1]})
    ax = axs[0]
    for k, lab in (("u", "u  along the wind"), ("v", "v  across the wind"), ("w", "w  vertical")):
        fc, yc = logbin(f, f * P[k][1:], 0.01, 25, 60)
        ax.loglog(fc, yc, color=COL[k], lw=2, label=lab)
    fc, yu = logbin(f, f * P["u"][1:], 0.01, 25, 60)
    i0 = np.argmin(np.abs(fc - 1.0))
    guide = 1.35 * yu[i0] * (fc / fc[i0]) ** (-2.0 / 3.0)
    m = (fc > 0.25) & (fc < 8)
    ax.loglog(fc[m], guide[m], "k--", lw=1.3, label="−2/3 slope: what Kolmogorov's theory predicts")
    for ch in peaks:
        ax.axvline(peaks[ch], color=icol[ch], lw=1, ls=":")
    ax.axvspan(0.01, 0.1, color="0.93")
    tr = ax.get_xaxis_transform()
    ax.text(0.0115, 0.04, "big, slow eddies\n(these carry the flux)", transform=tr, fontsize=9, color="0.25", va="bottom")
    ax.text(0.30, 0.04, "inertial subrange:\nenergy passes down to smaller eddies", transform=tr, fontsize=9, color="0.25", va="bottom")
    ax.text(14.5, 0.04, "sonic's own\nfiltering", transform=tr, fontsize=9, color="0.25", va="bottom")
    ax.set_ylabel("f × power   ((m/s)²)")
    ax.set_title("Wind: energy is highest at slow time scales and falls off as a power law toward fast ones")
    ax.legend(loc="lower left", fontsize=9, bbox_to_anchor=(0.0, 0.14), ncol=2)
    band = (f >= 0.5) & (f <= 3.0)
    rw = np.sum(P["w"][1:][band]) / np.sum(P["u"][1:][band])
    rv = np.sum(P["v"][1:][band]) / np.sum(P["u"][1:][band])
    ax.text(0.99, 0.99, "S_w / S_u (0.5 to 3 Hz) = %.2f      S_v / S_u = %.2f\nisotropic turbulence predicts 4/3 = 1.33" % (rw, rv),
            transform=ax.transAxes, ha="right", va="top", fontsize=10, bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    ax2 = axs[1]
    for ch, lab in (("ax", "IMU x (south)"), ("ay", "IMU y (east)"), ("az", "IMU z (up)")):
        fc, yc = logbin(f, f * P[ch][1:], 0.01, 25, 110)
        ax2.loglog(fc, yc, lw=1.8, color=icol[ch], label="%s: peak at %.2f Hz" % (lab, peaks[ch]))
        ax2.axvline(peaks[ch], color=icol[ch], lw=1, ls=":")
    ax2.set_ylabel("f × power   ((m/s²)²)")
    ax2.set_xlabel("frequency (Hz)")
    ax2.set_title("IMU acceleration: each axis has a resonance where the mount likes to vibrate (dotted lines, repeated in the top panel)")
    ax2.legend(loc="upper left", fontsize=9)
    ax2.set_xlim(0.01, 25)
    fig.suptitle("Figure 3.  Power spectra: how the energy is spread over frequency\n(average of the strongest-wind half hours, mean %.1f m/s)" % Uavg,
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(out, "fig3_spectra.png"))
    plt.close(fig)
    # is the vertical resonance steady through the day?  (a fixed structural mode does not move with the wind)
    steady = []
    for r in rows:
        s0, s1 = r["sl"]
        f2, p2 = signal.welch(D["imu"][s0:s1, 2], fs=D["fs"], nperseg=2048, detrend="linear")
        m2 = (f2 >= 2.5) & (f2 <= 6.0)
        steady.append((r["U"], float(f2[m2][np.argmax(p2[m2])])))
    return {"spectra_strong_wind_mean_ms": Uavg, "Sw_over_Su_0p5_3Hz": float(rw), "Sv_over_Su_0p5_3Hz": float(rv), "imu_resonances_hz": peaks,
            "imu_z_peak_by_window_hz": [round(x[1], 2) for x in steady], "imu_z_peak_vs_windspeed_corr": float(np.corrcoef([x[0] for x in steady], [x[1] for x in steady])[0, 1])}

def fig4_coherence(D, out):
    coh = coherence_table(D["son"], D["imu"], D["fs"])
    K = int(2 * len(D["ts"]) / welch_nper(D["fs"]))
    sig = 1 - 0.05 ** (1.0 / max(K - 1, 1))
    if D["coords"] == "instrument":
        pairs = [("u", "ax", "u (instrument, toward the arm)  vs  IMU x (points toward the head)"), ("v", "ay", "v (instrument)  vs  IMU y"),
                 ("w", "az", "w (vertical)  vs  IMU z (up)")]
    else:
        pairs = [("v", "ax", "v (north)  vs  IMU x (points south)"), ("u", "ay", "u (east)  vs  IMU y (points east)"), ("w", "az", "w (vertical)  vs  IMU z (up)")]
    fig, axs = plt.subplots(3, 1, figsize=(11, 9.5), sharex=True)
    peaks = {}
    for ax, (c, ch, title) in zip(axs, pairs):
        f, g2 = coh[(c, ch)]
        ax.axvspan(0.01, 0.5, color=COL["good"], alpha=0.6)
        ax.axvspan(0.5, 30, color=COL["shade"], alpha=0.5)
        ax.semilogx(f[1:], g2[1:], color=COL[c], lw=1.1)
        ax.axhline(sig, color="0.4", ls="--", lw=1)
        m = (f >= 0.1) & (f <= 15)
        i = int(np.argmax(g2[m]))
        peaks[c + "-" + ch] = (float(g2[m][i]), float(f[m][i]))
        ax.set_ylim(0, 0.5)
        ax.set_ylabel("coherence")
        ax.set_title(title)
        xt = f[m][i] * (2.2 if f[m][i] < 1 else 0.28)
        ax.annotate("peak %.2f at %.2f Hz" % (g2[m][i], f[m][i]), xy=(f[m][i], g2[m][i]), xytext=(xt, g2[m][i] + 0.10),
                    arrowprops=dict(arrowstyle="-|>", color="0.3"), fontsize=10, bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    axs[0].text(0.012, 0.49, "below 0.5 Hz: the WIND pushes the tower\n(cause and effect: this is real turbulence, do not remove it)", fontsize=9, va="top")
    axs[0].text(0.6, 0.49, "above 0.5 Hz: the structure vibrates\n(the only part that could contaminate the sonic)", fontsize=9, va="top")
    axs[1].text(0.012, 0.47, "dashed line = level that chance alone exceeds only 5%% of the time (%.3f)" % sig, fontsize=9, color="0.3", va="top")
    axs[-1].set_xlabel("frequency (Hz)")
    axs[-1].set_xlim(0.01, 30)
    fig.suptitle("Figure 4.  Coherence: where the sonic and the IMU move together   (0 = unrelated, 1 = identical)", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(os.path.join(out, "fig4_coherence.png"))
    plt.close(fig)
    return {"coherence_peaks": peaks, "coherence_chance_level": float(sig), "coherence_averages": K}

def fig5_motion_size(D, out):
    ph = D["phys"]
    lo, hi, rs, rp, share, chg_p, chg_m = ph["rows"][-1]
    fs = D["fs"]
    needed = {}
    for c in "uvw":
        tot = 0.0
        for a, b in ((0.5, 1.0), (1.0, 3.0), (3.0, 6.0), (6.0, 10.0)):
            b0 = sum(band_variance(D["son"][c][bl], fs, a, b) for bl in D["blocks"])
            b1 = sum(band_variance(D["corr"][c][bl], fs, a, b) for bl in D["blocks"])
            tot += max(0.0, b0 - b1)
        needed[c] = float(np.sqrt(tot))
    horiz = float(np.hypot(rp["u"], rp["v"]) / np.sqrt(2))
    plat = {"u": horiz, "v": horiz, "w": rp["w"]}
    fig, ax = plt.subplots(figsize=(10.5, 6.5))
    x = np.arange(3)
    wd = 0.26
    b1 = ax.bar(x - wd, [1000 * rs[c] for c in "uvw"], wd, color="0.65", label="wind fluctuation the sonic measures")
    b2 = ax.bar(x, [1000 * plat[c] for c in "uvw"], wd, color=COL["phys"], label="platform velocity at the sonic centre (from the IMU)")
    b3 = ax.bar(x + wd, [1000 * needed[c] for c in "uvw"], wd, color="white", edgecolor=COL["stat"], hatch="///",
                label="motion the data-learned fit would need to explain what it removed")
    if D["boom"]:
        for xi, c in zip(x, "uvw"):
            ax.errorbar(xi, 1000 * plat[c], yerr=[[0], [1000 * plat[c] * (D["boom"]["amplification"] - 1)]], color="k", capsize=4, lw=1.2)
        fig.text(0.5, 0.012, "black whisker: a uniform %.2f m cantilever flexing in its first bending mode could raise the red bar by at most about %.1f×" % (
            D["boom"]["clamp_to_centre"], D["boom"]["amplification"]), ha="center", fontsize=9, color="0.2")
    ax.set_yscale("log")
    amp = D["boom"]["amplification"] if D["boom"] else 1.0
    for bars, top in ((b1, 1.0), (b2, amp), (b3, 1.0)):
        for r_ in bars:
            ax.text(r_.get_x() + r_.get_width() / 2, r_.get_height() * top * 1.18, "%.0f" % r_.get_height() if r_.get_height() >= 10 else "%.1f" % r_.get_height(),
                    ha="center", fontsize=9)
    ax.set_xticks(x)
    ax.set_xticklabels([comp_labels(D["coords"])[c] for c in "uvw"])
    ax.set_ylabel("RMS speed, 0.2 to 10 Hz   (mm/s, log scale)")
    ax.set_ylim(1, 1500)
    ax.legend(loc="upper right", fontsize=9)
    fig.suptitle("Figure 5.  Is the tower motion big enough to matter?\n"
                 "The sonic's measuring volume moves a few mm/s; the wind it measures wiggles by hundreds", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0.03, 1, 0.91))
    fig.savefig(os.path.join(out, "fig5_motion_size.png"))
    plt.close(fig)
    return {"wind_rms_mms": {c: 1000 * rs[c] for c in "uvw"}, "platform_rms_mms": {c: 1000 * plat[c] for c in "uvw"},
            "needed_rms_mms": {c: 1000 * needed[c] for c in "uvw"}, "platform_share_pct": share, "heading": ph["heading"], "heading_source": ph["heading_source"]}

def fig6_flux(D, rows, cos, fco, out, args):
    z = 32.0
    fs = D["fs"]
    W = len(rows)
    # ensemble: normalised cospectrum versus normalised frequency, and pooled ogive
    fig, axs = plt.subplots(1, 2, figsize=(14, 6))
    ax = axs[0]
    nb = 26
    for k, lab in (("raw", "as recorded"), ("phys", "physical correction (IMU velocity)"), ("stat", "data-learned correction")):
        acc = []
        for i, r in enumerate(rows):
            ustar2 = np.sqrt(r["raw_uw"] ** 2 + r["raw_vw"] ** 2)
            if ustar2 < 0.02:
                continue
            f = fco[1:]
            n = f * z / r["U"]
            y = f * cos[k][i][1:] / ustar2
            nc, yc = logbin(n, y, 0.003, 30, nb)
            full = np.full(nb, np.nan)
            edges = np.logspace(np.log10(0.003), np.log10(30), nb + 1)
            cen = np.sqrt(edges[:-1] * edges[1:])
            for a, b in zip(nc, yc):
                full[np.argmin(np.abs(cen - a))] = b
            acc.append(full)
        acc = np.array(acc)
        m = np.nanmean(acc, axis=0)
        edges = np.logspace(np.log10(0.003), np.log10(30), nb + 1)
        cen = np.sqrt(edges[:-1] * edges[1:])
        ax.plot(cen, -m, "o-" if k == "raw" else "-", ms=4, color=COL[k], lw=2 if k == "raw" else 1.4, label=lab)
    nn = np.logspace(0.3, 1.4, 20)
    ax.loglog(nn, 0.12 * nn ** (-4.0 / 3.0), "k--", lw=1, label="−4/3 slope (inertial subrange)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("normalised frequency  n = f·z/U   (z = 32 m)")
    ax.set_ylabel("−f·Co(u′w′) / u*²")
    ax.set_title("Momentum-flux cospectrum: which time scales carry the flux")
    ax.legend(fontsize=9, loc="lower left")
    ax.set_ylim(1e-4, 3)
    # pooled ogive in Hz
    ax = axs[1]
    f = fco
    df = f[1] - f[0]
    res = {}
    for k, lab in (("raw", "as recorded"), ("phys", "physical correction"), ("stat", "data-learned correction")):
        co = np.mean(cos[k], axis=0)
        og = np.cumsum(co[::-1])[::-1] * df
        res[k] = og
    tot = res["raw"][1]
    for k, lab in (("raw", "as recorded"), ("phys", "physical correction"), ("stat", "data-learned correction")):
        ax.semilogx(f[1:], res[k][1:] / tot, color=COL[k], lw=2.2 if k == "raw" else 1.4, label=lab)
    ax.axvspan(0.5, 30, color=COL["shade"], alpha=0.6)
    ax.text(0.62, 0.55, "band where the\ncorrection acts", fontsize=10, color="0.3")
    og_raw = res["raw"]
    i05 = int(np.argmin(np.abs(f - 0.5)))
    share = float(og_raw[i05] / og_raw[1])
    ax.axvline(0.5, color="0.4", ls="--", lw=1)
    ax.annotate("only %.1f%% of the flux\nis carried above 0.5 Hz" % (100 * share), xy=(0.5, share), xytext=(0.05, 0.25 + share),
                arrowprops=dict(arrowstyle="-|>", color="0.3"), fontsize=10)
    ax.set_xlim(0.003, 30)
    ax.set_ylim(-0.1, 1.15)
    ax.set_xlabel("frequency (Hz)")
    ax.set_ylabel("fraction of the flux carried above this frequency")
    ax.set_title("Ogive: cumulative flux, summed from fast to slow")
    ax.legend(loc="center left", fontsize=9)
    fig.suptitle("Figure 6.  Does it change the flux?   The momentum flux is carried by slow eddies; the band the correction acts on carries very little of it",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(out, "fig6_flux_cospectrum_ogive.png"))
    plt.close(fig)
    return {"flux_share_above_0p5Hz_pct": 100 * share, "n_windows": W}

def fig7_timing(D, out):
    cand = D["cand"]
    t0 = D["ts"][0]
    fig, ax = plt.subplots(figsize=(11, 5))
    marks = {"u-ay": "o", "w-az": "s", "u-gz": "^", "w-gy": "D"}
    for p, m in marks.items():
        kept = [c for c in cand if c["pair"] == p and c["ok"]]
        rej = [c for c in cand if c["pair"] == p and not c["ok"] and np.isfinite(c["delay"])]
        ax.plot([(c["t"] - t0) / 3600 for c in rej], [1000 * c["delay"] for c in rej], m, mfc="none", mec="0.7", ms=6)
        ax.plot([(c["t"] - t0) / 3600 for c in kept], [1000 * c["delay"] for c in kept], m, color=COL["stat"], ms=7, label=p)
    ax.axhline(1000 * D["offset"], color="r", ls="--", label="used: %.0f ms" % (1000 * D["offset"]))
    ax.set_ylim(-250, 800)
    ax.set_xlabel("hours after %s UTC" % clock(t0))
    ax.set_ylabel("IMU time stamps late by (ms)")
    ax.set_title("Grey hollow: rejected (too few coherent frequencies).  Coloured: kept")
    ax.legend(ncol=5, fontsize=9, loc="lower right")
    fig.suptitle("Figure 7 (appendix).  Timing offset between the IMU and the sonic, by sensor pair and half hour", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(out, "fig7_timing_offset.png"))
    plt.close(fig)
    kept = [c["delay"] for c in cand if c["ok"]]
    return {"offset_ms": 1000 * D["offset"], "kept_estimates": len(kept), "candidates": len(cand),
            "kept_range_ms": [1000 * min(kept), 1000 * max(kept)] if kept else None}

def series_30s(D, s0, secs=30.0, band=(1.0, 10.0)):
    """The `secs` seconds starting at sample s0, band-passed (default 1 to 10 Hz), for each wind component:
    raw (as recorded), after the physical correction, the platform motion the physical correction adds, and the part a data-learned
    fit predicts from the IMU (a diagnostic). The record around the stretch is filtered so the stretch has no filter edges."""
    fs = D["fs"]
    n = int(secs * fs)
    pad = int(10 * fs)
    a, b = max(0, s0 - pad), min(len(D["ts"]), s0 + n + pad)
    sos = signal.butter(4, [band[0], min(band[1], 0.45 * fs)], btype="band", fs=fs, output="sos")
    out = {"t": np.arange(n) / fs, "start": float(D["ts"][s0]), "band": band}
    for c in "uvw":
        raw = signal.sosfiltfilt(sos, D["son"][c][a:b])[s0 - a:s0 - a + n]
        phys = signal.sosfiltfilt(sos, D["phys"]["corrected"][c][a:b])[s0 - a:s0 - a + n]
        stat = signal.sosfiltfilt(sos, D["corr"][c][a:b])[s0 - a:s0 - a + n]
        out[c] = {"raw": raw, "after_phys": phys, "platform": phys - raw, "predicted": raw - stat}
    return out


def plot_series_30s(ax, ser, c, label, legend=False, compact=False):
    """One panel of the 30-second before/after comparison."""
    t, q = ser["t"], ser[c]
    lo, hi = ser["band"]
    ax.plot(t, q["raw"], color="0.55", lw=1.5, label=("sonic wind, %g to %g Hz, as recorded" % (lo, hi)) if compact else ("sonic %s, %g to %g Hz, as recorded" % (c, lo, hi)))
    ax.plot(t, q["predicted"], color="#d62728", lw=1.1, label="part a data-learned fit predicts from the IMU (diagnostic)")
    ax.plot(t, q["after_phys"], color="#1f77b4", lw=1.0, label="after the physical correction")
    ax.plot(t, q["platform"], color="#1e9e45", lw=1.7, label="platform motion the physical correction adds")      # green: orange sat too close to the red
    ymax = max(float(np.max(np.abs(q["raw"]))), 1e-6)
    ax.set_ylim(-1.15 * ymax, (1.75 if legend else 1.2) * ymax)
    ax.set_xlim(0, t[-1])
    ax.set_ylabel("%s (m/s)" % label)
    txt = ("platform %.1f | data-learned %.0f | sonic %.0f mm/s" if compact else
           "RMS in this stretch:  platform motion %.1f mm/s   |   data-learned prediction %.0f mm/s   |   sonic %.0f mm/s")
    ax.text(0.01, 0.04, txt % (1000 * np.std(q["platform"]), 1000 * np.std(q["predicted"]), 1000 * np.std(q["raw"])), transform=ax.transAxes,
            fontsize=8 if compact else 8.5, bbox=dict(boxstyle="round", fc="white", ec="0.8"))
    if legend:
        ax.legend(loc="upper right", ncol=2, fontsize=8, framealpha=0.9)


def fig8_spectra_before_after(D, rows, spec, fsp, out, args):
    """The wind spectra before and after the correction (average over the strongest-wind half hours, as in Figure 3)."""
    order = np.argsort([r["U"] for r in rows])[::-1]
    idx = order[:max(2, int(round(0.4 * len(rows))))]
    P = {k: np.mean([spec[i][k] for i in idx], axis=0) for k in spec[0]}
    Uavg = float(np.mean([rows[i]["U"] for i in idx]))
    f = fsp[1:]
    lab = {"u": "u  along the wind", "v": "v  across the wind", "w": "w  vertical"}
    fig, axs = plt.subplots(2, 3, figsize=(16, 9), sharex=True, gridspec_kw={"height_ratios": [1.5, 1]})
    for j, k in enumerate("uvw"):
        fc, y0 = logbin(f, f * P[k][1:], 0.01, 25, 50)
        fc, y1 = logbin(f, f * P[k + "_phys"][1:], 0.01, 25, 50)
        fc, y2 = logbin(f, f * P[k + "_stat"][1:], 0.01, 25, 50)
        ax = axs[0, j]
        ax.axvspan(1, 6, color=COL["shade"], alpha=0.5, lw=0)
        ax.loglog(fc, y0, color="0.6", lw=4.0, label="before (as recorded)")
        ax.loglog(fc, y1, color=COL["phys"], lw=1.5, label="after the physical correction")
        ax.loglog(fc, y2, color=COL["stat"], lw=1.5, ls="--", label="after the data-learned correction (diagnostic)")
        ax.set_title(lab[k], color=COL[k])
        ax.set_ylabel("f × power   ((m/s)²)" if j == 0 else "")
        if j == 0:
            ax.legend(loc="lower left", fontsize=8.5)
        bx = axs[1, j]
        bx.axvspan(1, 6, color=COL["shade"], alpha=0.5, lw=0)
        bx.axhline(0, color="0.3", lw=0.8)
        bx.semilogx(fc, 100 * (y1 / y0 - 1), color=COL["phys"], lw=1.6, label="physical")
        bx.semilogx(fc, 100 * (y2 / y0 - 1), color=COL["stat"], lw=1.6, ls="--", label="data-learned")
        bx.set_xlabel("frequency (Hz)")
        bx.set_ylabel("change in power (%)" if j == 0 else "")
        if j == 0:
            bx.legend(loc="best", fontsize=8.5)
    bands = [(0.05, 0.5), (0.5, 1.0), (1.0, 3.0), (3.0, 6.0), (6.0, 10.0), (1.0, 6.0)]
    chg = {}
    for k in "uvw":
        chg[k] = {}
        for tag in ("phys", "stat"):
            chg[k][tag] = {}
            for lo, hi in bands:
                m = (f >= lo) & (f < hi)
                chg[k][tag]["%g-%g Hz" % (lo, hi)] = float(100 * (P[k + "_" + tag][1:][m].sum() / P[k][1:][m].sum() - 1))
    worst_p = max(abs(chg[k]["phys"][b]) for k in "uvw" for b in chg[k]["phys"])
    worst_s = max(abs(chg[k]["stat"][b]) for k in "uvw" for b in chg[k]["stat"])        # over the broad bands (0.05-0.5, 0.5-1, 1-3, 3-6, 6-10 and 1-6 Hz)
    fig.suptitle("Figure 8.  The wind spectra before and after the correction   (average of the strongest-wind half hours, mean %.1f m/s)\n"
                 "physical correction: at most %.2f%% change in power in any broad band (single narrow frequencies below can reach a few %%);   data-learned correction (a diagnostic): up to %.1f%%\n"
                 "shaded: 1 to 6 Hz, where the mount vibrates"
                 % (Uavg, worst_p, worst_s), fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(os.path.join(out, "fig8_spectra_before_after.png"))
    plt.close(fig)
    return {"spectra_change_pct": chg, "spectra_change_worst_pct": {"phys": worst_p, "stat": worst_s}}


def fig9_example_timeseries(D, out):
    """A 30-second stretch with strong platform motion: the wind before and after the correction (the 'old' time-series comparison)."""
    fs = D["fs"]
    n = int(30 * fs)
    x = np.where(D["shock"], 0.0, D["imu_mag"]) ** 2
    cs = np.concatenate([[0.0], np.cumsum(x)])
    s0 = int(np.argmax(cs[n:] - cs[:-n]))                                  # the 30 s with the strongest (non-jolt) IMU motion
    ser = series_30s(D, s0)
    lab = comp_labels(D["coords"])
    fig, axs = plt.subplots(3, 1, figsize=(13, 10), sharex=True)
    for ax, c in zip(axs, "wuv"):
        plot_series_30s(ax, ser, c, lab[c], legend=(c == "w"))
    axs[-1].set_xlabel("seconds from %s UTC" % clock(ser["start"], "%H:%M:%S"))
    fig.suptitle("Figure 9.  A 30-second stretch with strong platform motion (1 to 10 Hz):\nthe sonic wind before and after the correction", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(out, "fig9_example_timeseries.png"))
    plt.close(fig)
    return {"example_30s": {"start_utc": clock(ser["start"], "%Y-%m-%d %H:%M:%S"),
                            "platform_rms_mms": {c: float(1000 * np.std(ser[c]["platform"])) for c in "uvw"},
                            "data_learned_rms_mms": {c: float(1000 * np.std(ser[c]["predicted"])) for c in "uvw"},
                            "sonic_rms_mms": {c: float(1000 * np.std(ser[c]["raw"])) for c in "uvw"}}}


# =============================================================================
#  SUMMARY AND MAIN
# =============================================================================
def compass(deg):
    names = ["N", "NNE", "NE", "ENE", "E", "ESE", "SE", "SSE", "S", "SSW", "SW", "WSW", "W", "WNW", "NW", "NNW"]
    return names[int((deg % 360) / 22.5 + 0.5) % 16]


def comp_labels(coords):
    if coords == "instrument":
        return {"u": "u (instrument)", "v": "v (instrument)", "w": "w (up)"}
    return {"u": "u (east)", "v": "v (north)", "w": "w (up)"}


def orientation_lines(heading, source, coords="geographic"):
    """How the IMU axes sit on the tower, in plain words (for figure footers). The IMU's +x faces the sonic head; the CSAT3's +u points the other way."""
    h = heading
    if coords == "instrument":
        return ["Axes: IMU x = sonic −u, IMU y = sonic −v, IMU z = sonic +w (fixed by the mounting). The winds are in instrument coordinates, so the correction",
                "is applied in the sonic's own axes and needs no heading.   Compass bearings, used only for wind directions: Vaz = %.0f° (%s), so sonic +u points to %.0f° (%s),"
                % ((h + 90) % 360, source, (h + 180) % 360, compass(h + 180)),
                "sonic +v to %.0f° (%s) and IMU +x (toward the sonic head) to %.0f° (%s)." % ((h + 90) % 360, compass(h + 90), h, compass(h))]
    return ["Axes: IMU +x (toward the sonic head) points to %.0f° (%s) and IMU +y to %.0f° (%s), so IMU +x = sonic −u and IMU −x = sonic +u (toward %.0f°, %s)."
            % (h, compass(h), (h - 90) % 360, compass(h - 90), (h + 180) % 360, compass(h + 180)),
            "Heading source: %s.   The winds are geographic: the correction is applied in east / north / up." % source]


def orientation_text(heading, source, coords="geographic"):
    """The same in one ASCII line (for summary.txt)."""
    return " ".join(orientation_lines(heading, source, coords)).replace("Axes: ", "", 1).replace("°", " deg").replace("−", "-")


def write_summary(N, path):
    L = []
    L.append("AC001 IMU vs sonic %s" % N["sonic"])
    L.append("IMU file(s): %s" % N["imu_file"])
    L.append("Record: %s to %s UTC, %.1f hours, %d complete %g-minute windows" % (N["start"], N["end"], N["hours"], N["windows"], N["window_min"]))
    L.append("Sonic winds: %s coordinates" % N["coords"])
    L.append("Orientation: " + orientation_text(N["heading"], N["heading_source"], N["coords"]))
    L.append("30-minute mean wind %.1f to %.1f m/s; u* %.2f to %.2f m/s" % (N["wind_speed_range"][0], N["wind_speed_range"][1], N["ustar_range_raw"][0], N["ustar_range_raw"][1]))
    L.append("IMU shaking (1 to 10 Hz) %.0f to %.0f mm/s2; correlation with wind speed r = %.2f" % (N["imu_rms_range_mms2"][0], N["imu_rms_range_mms2"][1], N["imu_wind_corr"]))
    L.append("IMU time stamps are %.0f ms late (%d of %d estimates kept)" % (N["offset_ms"], N["kept_estimates"], N["candidates"]))
    L.append("IMU resonances (Hz): x %.2f, y %.2f, z %.2f" % (N["imu_resonances_hz"]["ax"], N["imu_resonances_hz"]["ay"], N["imu_resonances_hz"]["az"]))
    pk = N["coherence_peaks"]
    L.append("Coherence peaks (chance level %.3f): " % N["coherence_chance_level"] + "; ".join("%s %.2f at %.2f Hz" % (k, v[0], v[1]) for k, v in pk.items()))
    L.append("Isotropy test S_w/S_u = %.2f, S_v/S_u = %.2f (isotropic turbulence: 1.33)" % (N["Sw_over_Su_0p5_3Hz"], N["Sv_over_Su_0p5_3Hz"]))
    w, p, nd = N["wind_rms_mms"], N["platform_rms_mms"], N["needed_rms_mms"]
    L.append("Wind fluctuation RMS (0.2 to 10 Hz): u %.0f, v %.0f, w %.0f mm/s" % (w["u"], w["v"], w["w"]))
    L.append("Platform velocity at the sonic centre:  u %.1f, v %.1f, w %.1f mm/s   (share of wind variance: %s)" % (
        p["u"], p["v"], p["w"], ", ".join("%s %.3f%%" % (c, N["platform_share_pct"][c]) for c in "uvw")))
    if N.get("boom"):
        L.append("A flexing boom could raise that by at most about %.1fx" % N["boom"]["amplification"])
    L.append("Motion the data-learned fit would need: u %.0f, v %.0f, w %.0f mm/s (%.0fx, %.0fx, %.0fx the measured)" % (
        nd["u"], nd["v"], nd["w"], nd["u"] / p["u"], nd["v"] / p["v"], nd["w"] / p["w"]))
    L.append("Share of the momentum flux carried above 0.5 Hz: %.1f%%" % N["flux_share_above_0p5Hz_pct"])
    e, m = N["effect_on_windows_largest_pct"], N["effect_on_windows_median_pct"]
    L.append("Effect of the physical correction per window: u* median %+.3f%% (largest %.2f%%), TKE median %+.3f%% (largest %.2f%%)" % (
        m["phys"]["ustar"], e["phys"]["ustar"], m["phys"]["tke"], e["phys"]["tke"]))
    L.append("Effect of the data-learned correction per window: u* median %+.3f%% (largest %.2f%%), TKE median %+.3f%% (largest %.2f%%)" % (
        m["stat"]["ustar"], e["stat"]["ustar"], m["stat"]["tke"], e["stat"]["tke"]))
    ch = N["spectra_change_pct"]
    L.append("Change in wind power after the correction, 1 to 6 Hz, strongest-wind windows:  physical u %+.2f%%, v %+.2f%%, w %+.2f%%;  data-learned u %+.1f%%, v %+.1f%%, w %+.1f%%" % (
        tuple(ch[k]["phys"]["1-6 Hz"] for k in "uvw") + tuple(ch[k]["stat"]["1-6 Hz"] for k in "uvw")))
    ex = N["example_30s"]
    L.append("30-second example (%s UTC): platform motion RMS u %.1f, v %.1f, w %.1f mm/s; a data-learned fit would predict u %.0f, v %.0f, w %.0f mm/s from the IMU" % (
        ex["start_utc"], ex["platform_rms_mms"]["u"], ex["platform_rms_mms"]["v"], ex["platform_rms_mms"]["w"],
        ex["data_learned_rms_mms"]["u"], ex["data_learned_rms_mms"]["v"], ex["data_learned_rms_mms"]["w"]))
    share = max(N["platform_share_pct"].values())
    ratio = min(nd[c] / p[c] for c in "uvw")
    if share < 0.5 and e["phys"]["ustar"] < 1.0:
        L.append("VERDICT: tower motion is negligible for these data (under 0.5% of the wind variance, under 1% effect on u*).")
    else:
        L.append("VERDICT: tower motion MAY MATTER for these data (%.2f%% of the wind variance, up to %.2f%% effect on u*): look at figures 5 and 6." % (share, e["phys"]["ustar"]))
    if ratio > 5:
        L.append("The data-learned correction would need at least %.0fx more motion than measured, so what it removes is mostly real wind that moves the tower." % ratio)
    text = "\n".join(L) + "\n"
    open(path, "w").write(text)
    return text


def main():
    ap = argparse.ArgumentParser(description="Compare an AC001 IMU with its sonic anemometer and draw the figure set.")
    ap.add_argument("--imu", nargs="+", required=True, help="AC001 text file(s) or a folder")
    ap.add_argument("--sonic-dir", required=True, help="folder with the sonic NetCDF files")
    ap.add_argument("--sonic-pattern", default=None, help="file name pattern of the sonic files; by default isfs_*_hr_*.nc of any product is found")
    ap.add_argument("--out", default="figures", help="output folder")
    ap.add_argument("--sonic", default="auto", help="sonic variable suffix such as 32m_tt, or auto")
    ap.add_argument("--profile", default="C", help="IMU profile tag: C (60 Hz) or R (120 Hz)")
    ap.add_argument("--imu-clock-hours", type=float, default=0.0)
    ap.add_argument("--imu-offset-s", type=float, default=None, help="use this timing offset instead of measuring it")
    ap.add_argument("--lever-arm", type=float, nargs=3, default=list(LEVER_ARM_IN), metavar=("X", "Y", "Z"))
    ap.add_argument("--lever-arm-units", choices=["m", "in"], default="in")
    ap.add_argument("--boom", nargs=3, default=list(BOOM), metavar=("TOTAL", "CLAMPED", "TIP_TO_CENTRE"))
    ap.add_argument("--heading", default=HEADING, help="file, file+90, file-90, auto, or degrees")
    ap.add_argument("--coords", choices=["auto", "geographic", "instrument"], default="auto",
                    help="coordinates of the sonic winds; auto reads them from the sonic files")
    ap.add_argument("--phys-hp", type=float, default=0.1)
    ap.add_argument("--window-min", type=float, default=30.0)
    args = ap.parse_args()

    t_start = time.time()
    if struct.calcsize("P") * 8 < 64:
        say("WARNING: this is 32-bit Python; a long record will run out of memory. Install 64-bit Python.")
    imu_files = list_imu_files(args.imu)
    sonic_files = find_sonic_files(args.sonic_dir, args.sonic_pattern)
    if not sonic_files:
        sys.exit("No sonic files found in %s (looked for %s)" % (args.sonic_dir, args.sonic_pattern or "isfs_*_hr_*.nc"))
    os.makedirs(args.out, exist_ok=True)
    try:
        D = prepare(args, imu_files, sonic_files)
    except MemoryError:
        sys.exit("Out of memory. Check that this is 64-bit Python (python -c \"import struct; print(struct.calcsize('P')*8)\" should print 64), "
                 "close other programs, and if you are in WSL raise its memory limit in .wslconfig. As a workaround run the two halves "
                 "of the day separately (one --imu file each).")
    say("Half-hour statistics, spectra, cospectra ...")
    rows, cos, fco, spec, fsp = window_analysis(D, args)
    N = {"imu_file": ", ".join(os.path.basename(f) for f in imu_files), "sonic": D["suffix"], "start": clock(D["ts"][0], "%Y-%m-%d %H:%M:%S"),
         "end": clock(D["ts"][-1], "%H:%M:%S"), "hours": (D["ts"][-1] - D["ts"][0]) / 3600, "windows": len(rows), "window_min": args.window_min,
         "sonic_rate_hz": D["fs"], "rotate_degrees": D["rot_deg"], "coords": D["coords"], "vaz": D["vaz"], "lever_arm_m": list(D["lever"]), "boom": D["boom"]}
    if len(rows) < 2:
        sys.exit("Fewer than two complete windows: the record is too short for this analysis.")
    say("Drawing the figures ...")
    N.update(fig1_reynolds(D, rows, args.out, args))
    N.update(fig2_conditions(D, rows, args.out))
    N.update(fig3_spectra(D, rows, spec, fsp, args.out, args))
    N.update(fig4_coherence(D, args.out))
    N.update(fig5_motion_size(D, args.out))
    N.update(fig6_flux(D, rows, cos, fco, args.out, args))
    N.update(fig7_timing(D, args.out))
    N.update(fig8_spectra_before_after(D, rows, spec, fsp, args.out, args))
    N.update(fig9_example_timeseries(D, args.out))

    with open(os.path.join(args.out, "windows.csv"), "w") as fh:
        fh.write("start_utc,mean_speed_ms,dir_from_deg,imu_rms_mms2,ustar_raw,ustar_phys,ustar_stat,tke_raw,tke_phys,tke_stat,wtc_raw,wtc_phys,wtc_stat\n")
        for r in rows:
            fh.write("%s,%.2f,%.0f,%.1f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f\n" % (
                clock(r["start"], "%Y-%m-%d %H:%M"), r["U"], r["dir_from"], 1000 * r["imu_rms_ms2"], r["raw_ustar"], r["phys_ustar"], r["stat_ustar"],
                r["raw_tke"], r["phys_tke"], r["stat_tke"], r["raw_wtc"], r["phys_wtc"], r["stat_wtc"]))

    def rel(k, q):
        a = np.array([r["raw_" + q] for r in rows])
        b = np.array([r[k + "_" + q] for r in rows])
        return float(np.median(100 * (b - a) / np.abs(a)))

    def relmax(k, q):
        a = np.array([r["raw_" + q] for r in rows])
        b = np.array([r[k + "_" + q] for r in rows])
        return float(np.max(100 * np.abs((b - a) / a)))
    N["effect_on_windows_median_pct"] = {k: {q: rel(k, q) for q in ("ustar", "tke", "wtc")} for k in ("phys", "stat")}
    N["effect_on_windows_largest_pct"] = {k: {q: relmax(k, q) for q in ("ustar", "tke")} for k in ("phys", "stat")}
    N["effect_on_wtc_largest_abs_Kms"] = {k: float(np.max(np.abs([r[k + "_wtc"] - r["raw_wtc"] for r in rows]))) for k in ("phys", "stat")}
    N["wtc_typical_abs_Kms"] = float(np.median([abs(r["raw_wtc"]) for r in rows]))
    N["ustar_range_raw"] = [float(min(r["raw_ustar"] for r in rows)), float(max(r["raw_ustar"] for r in rows))]
    N["timing_offset_ms"] = 1000 * D["offset"]
    with open(os.path.join(args.out, "numbers.json"), "w") as fh:
        json.dump(N, fh, indent=2, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o))
    text = write_summary(N, os.path.join(args.out, "summary.txt"))
    say("\n" + "=" * 78 + "\n" + text + "=" * 78)
    say("Done in %.0f s. Figures, summary.txt, numbers.json and windows.csv are in %s" % (time.time() - t_start, args.out))


if __name__ == "__main__":
    main()
