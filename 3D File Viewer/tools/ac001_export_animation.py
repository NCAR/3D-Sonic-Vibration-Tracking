#!/usr/bin/env python3
"""
ac001_export_animation.py - cut a time window out of the IMU and sonic data and write a small JSON file that boom_viewer.html plays.
numpy + scipy only; needs ac001_apply_correction.py in the same folder (it reuses its reader and integrator).

    python3 ac001_export_animation.py --imu AC001_20261217a.txt AC001_20261217b.txt --sonic-dir /data/sonic \
            --start "2026-12-17 20:41:17" --duration 60 --out clip_windy.json

WHAT IS IN THE FILE (30 frames per second by default, ~100 kB per minute)
    wind    the wind at the sonic in east / north / up (m/s), corrected for the platform's own velocity (true wind relative to the ground)
    d*      how far the sonic's measuring centre moved, in the boom's axes: x along the boom toward the head, y to the left, z up (mm)
    s*      the slow part of it (below 1 Hz): the whole assembly translating, i.e. the tower swaying
    f*      the fast part (above 1 Hz), y and z: the boom and sonic pivoting about the clamp
    meta    start time, boom geometry, how big the motion really is, how well the pivot model fits, a suggested exaggeration (at most 10), ...

HOW THE MOTION IS OBTAINED (same equations as the study, one more integration)
    V_plat = integral(a) + (omega - mean omega) x r        platform velocity at the sonic's centre (high-pass 0.1 Hz)
    disp   = integral(V_plat)                              displacement of the sonic's centre (high-pass 0.1 Hz)
    tilt   = integral(omega)                               rotation angle (only used to check the pivot model)
    Only motion between 0.25 and about 12 Hz is shown by default (--disp-highpass-hz): below that, the double integration is dominated by
    accelerometer offset and tilt errors (in a windy minute 17 of the 19 mm of y displacement came from 0.1 to 0.25 Hz, where it cannot be trusted).
"""
import argparse
import calendar
import datetime as dt
import glob
import json
import os
import re
import sys
from array import array

import numpy as np
from scipy import signal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
try:
    import ac001_apply_correction as AC
except ImportError:
    sys.exit("Put ac001_export_animation.py in the same folder as ac001_apply_correction.py.")

BOOM_TOTAL_M = 1.8302            # clamp to the sonic's measuring centre (1.5 m boom, 8 in clamped, 21 in beyond the free end)
IMU_FROM_CLAMP_M = 1.3349
BEARING_DEG = (AC.VAZ_DEG - 90.0) % 360.0       # compass bearing of the boom's x axis (toward the sonic head)
SPLIT_HZ = 1.0                  # below: tower sway (translation); above: the boom pivoting about its clamp
MAX_EXAGGERATION = 10.0


def parse_utc(s):
    for fmt in ("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M"):
        try:
            return float(calendar.timegm(dt.datetime.strptime(s, fmt).timetuple()))
        except ValueError:
            pass
    sys.exit("Cannot read the time '%s' (use YYYY-MM-DD HH:MM:SS, UTC)." % s)


def read_imu_window(paths, t0, t1, tag="C", clock_hours=0.0):
    """Only the log lines of the hours that touch [t0, t1] are parsed, so a day of text is skimmed quickly."""
    hours = []
    h = t0 - (t0 % 3600)
    while h <= t1 + 1:
        hours.append(dt.datetime.fromtimestamp(h + clock_hours * 3600, dt.timezone.utc).strftime("%Y %m %d %H:"))
        h += 3600
    prefixes = tuple(sorted(set(hours)))
    key = "," + tag + ","
    t, v = array("d"), array("f")
    day_cache = {}
    for path in paths:
        with open(path, "r", errors="ignore") as fh:
            for line in fh:
                if not line.startswith(prefixes) or key not in line:
                    continue
                p = line.split()
                fields = p[-1].replace("\\r\\n", "").strip().split(",")
                if len(fields) != 8:
                    continue
                try:
                    dk = (p[0], p[1], p[2])
                    if dk not in day_cache:
                        day_cache[dk] = float(calendar.timegm(dt.date(int(p[0]), int(p[1]), int(p[2])).timetuple()))
                    hh, mm, ss = p[3].split(":")
                    tt = day_cache[dk] + int(hh) * 3600 + int(mm) * 60 + float(ss) - clock_hours * 3600.0
                    vv = [float(x) for x in fields[2:]]
                except ValueError:
                    continue
                t.append(tt)
                v.extend(vv)
    if len(t) < 1000:
        sys.exit("Fewer than 1000 IMU samples found around that time. Check --start and the IMU files.")
    t = np.frombuffer(t, dtype=np.float64)
    v = np.frombuffer(v, dtype=np.float32).reshape(-1, 6)
    if not (np.diff(t) > 0).all():
        order = np.argsort(t, kind="stable")
        t, v = t[order], v[order]
        keep = np.concatenate([[True], np.diff(t) > 0])
        t, v = t[keep], v[keep]
    return AC.regular_timeline(t), v


def sonic_files_for(folder, pattern, t0, t1):
    """Sonic files whose hour touches the window (the hour is in the file name, e.g. ..._20261217_200000.nc)."""
    files = [f for f in sorted(glob.glob(os.path.join(folder, pattern))) if os.path.splitext(f)[1].lower() in (".nc", "")]
    out = []
    for f in files:
        m = re.search(r"(\d{8})_(\d{6})", os.path.basename(f))
        if m:
            a = float(calendar.timegm(dt.datetime.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M%S").timetuple()))
            if a <= t1 and a + 3600 >= t0:
                out.append(f)
        else:
            out.append(f)
    return out


def smooth_to_frames(t_src, x, frame_t, fps, src_rate, lowpass_hz=None):
    """Resample to the frame times: low-pass first (no aliasing), then interpolate."""
    x = np.asarray(x, float)
    if lowpass_hz:
        sos = signal.butter(4, min(lowpass_hz, 0.45 * src_rate), btype="low", fs=src_rate, output="sos")
        x = signal.sosfiltfilt(sos, x, axis=0)
    else:
        k = max(int(round(src_rate / fps)), 1)
        if k > 1:
            ker = np.ones(k) / k
            x = np.column_stack([np.convolve(x[:, j], ker, mode="same") for j in range(x.shape[1])]) if x.ndim == 2 else np.convolve(x, ker, mode="same")
    if x.ndim == 1:
        return np.interp(frame_t, t_src, x)
    return np.column_stack([np.interp(frame_t, t_src, x[:, j]) for j in range(x.shape[1])])


def build_clip(imu_files, sonic_dir, pattern, sonic, start, duration, fps, offset_s, hp_hz, lever, tag="C", clock_hours=0.0, disp_hp_hz=0.25):
    t0, t1 = start, start + duration
    pad = 150.0
    t_imu, imu = read_imu_window(imu_files, t0 - pad - offset_s, t1 + pad + offset_s, tag, clock_hours)
    fs = 1.0 / float(np.median(np.diff(t_imu)))
    if t_imu[0] > t0 + offset_s + 1.0 or t_imu[-1] < t1 + offset_s - 1.0:
        sys.exit("The IMU logs cover only %s to %s UTC, not the whole clip." % (dt.datetime.fromtimestamp(t_imu[0], dt.timezone.utc).strftime("%H:%M:%S"),
                                                                              dt.datetime.fromtimestamp(t_imu[-1], dt.timezone.utc).strftime("%H:%M:%S")))
    in_clip = (t_imu >= t0 + offset_s) & (t_imu <= t1 + offset_s)
    imu_gaps = int((np.diff(t_imu[in_clip]) > AC.GAP_S).sum())
    A, G = imu[:, :3].astype(float), imu[:, 3:].astype(float)
    Vplat = AC.integrate_hp(A, fs, hp_hz) + np.cross(G - G.mean(axis=0), lever)       # platform velocity at the sonic centre, IMU axes
    disp = AC.integrate_hp(Vplat, fs, disp_hp_hz)                                      # displacement of the sonic centre, IMU axes (m)
    tilt = AC.integrate_hp(G, fs, disp_hp_hz)                                          # rotation (rad)
    sos_lp = signal.butter(4, SPLIT_HZ, btype="low", fs=fs, output="sos")
    d_low = signal.sosfiltfilt(sos_lp, disp, axis=0)                                   # slow part: tower sway, the assembly translating
    d_high = disp - d_low                                                              # fast part: boom and sonic pivoting about the clamp
    # IMU shaking (1-10 Hz) in the clip: is the IMU above its noise floor?
    sos = signal.butter(4, [1.0, min(10.0, 0.45 * fs)], btype="band", fs=fs, output="sos")
    band = signal.sosfiltfilt(sos, A - A.mean(axis=0), axis=0)
    inside = (t_imu >= t0 + offset_s) & (t_imu <= t1 + offset_s)
    shaking = 1000.0 * float(np.sqrt(np.mean((band[inside] ** 2).sum(axis=1)))) if inside.any() else float("nan")

    frame_t = t0 + np.arange(int(duration * fps)) / fps
    stamp_t = t_imu - offset_s                                                         # the IMU stamps are late: sonic time of every IMU sample
    d_f = smooth_to_frames(stamp_t, disp, frame_t, fps, fs, lowpass_hz=12.0) * 1000.0  # mm
    s_f = smooth_to_frames(stamp_t, d_low, frame_t, fps, fs, lowpass_hz=12.0) * 1000.0
    h_f = smooth_to_frames(stamp_t, d_high, frame_t, fps, fs, lowpass_hz=12.0) * 1000.0
    r_f = smooth_to_frames(stamp_t, tilt, frame_t, fps, fs, lowpass_hz=12.0) * 1000.0  # mrad (only for the model check below)
    # does the fast motion look like a rigid pivot at the clamp (rotation / displacement of the IMU = 1 / 1.335 m = 0.75 mrad per mm) or a bending
    # beam (1.26)?  The IMU's own displacement and rotation, 1 to 6 Hz, inside the clip:
    check = None
    if shaking >= 50:
        sosb = signal.butter(4, [1.0, 6.0], btype="band", fs=fs, output="sos")
        dI, tI = signal.sosfiltfilt(sosb, AC.integrate_hp(AC.integrate_hp(A, fs, hp_hz), fs, hp_hz), axis=0)[inside] * 1000, signal.sosfiltfilt(sosb, tilt, axis=0)[inside] * 1000
        check = {"yaw_vs_lateral_mrad_per_mm": round(float(np.std(tI[:, 2]) / max(np.std(dI[:, 1]), 1e-9)), 2),
                 "pitch_vs_vertical_mrad_per_mm": round(float(np.std(tI[:, 1]) / max(np.std(dI[:, 2]), 1e-9)), 2),
                 "rigid_pivot_prediction": round(1.0 / IMU_FROM_CLAMP_M, 2), "bending_beam_prediction": 1.26}

    sfiles = sonic_files_for(sonic_dir, pattern, t0 - 2, t1 + 2)
    if not sfiles:
        sys.exit("No sonic file covers that time in %s." % sonic_dir)
    T, U, Vv, W = [], [], [], []
    for f in sfiles:
        t_s, d, shape, sfs = AC.read_sonic(f, sonic)
        keep = (t_s >= t0 - 1) & (t_s <= t1 + 1)
        T.append(t_s[keep])
        for lst, c in ((U, "u"), (Vv, "v"), (W, "w")):
            x = d[c][keep]
            lst.append(np.where(np.abs(x) > AC.FILL, np.nan, x))
    t_s = np.concatenate(T)
    wind_i = np.column_stack([np.concatenate(U), np.concatenate(Vv), np.concatenate(W)])
    if len(t_s) < 100:
        sys.exit("The sonic files hold too few samples in that window.")
    if t_s.min() > t0 + 1.5 or t_s.max() < t1 - 1.5:
        sys.exit("The sonic files cover only %s to %s UTC, not the whole clip (a sonic hour is missing?)." % (
            dt.datetime.fromtimestamp(t_s.min(), dt.timezone.utc).strftime("%H:%M:%S"), dt.datetime.fromtimestamp(t_s.max(), dt.timezone.utc).strftime("%H:%M:%S")))
    for j in range(3):
        bad = ~np.isfinite(wind_i[:, j])
        if bad.any() and (~bad).any():
            wind_i[bad, j] = np.interp(np.nonzero(bad)[0], np.nonzero(~bad)[0], wind_i[~bad, j])
    sg = np.array(AC.IMU_TO_SONIC)
    pv = np.column_stack([sg[k] * np.interp(t_s + offset_s, t_imu, Vplat[:, k]) for k in range(3)])      # platform velocity, sonic axes
    true_i = wind_i + pv                                                                # true wind relative to the ground, instrument axes
    vaz = np.radians(AC.VAZ_DEG)
    E = true_i[:, 0] * np.cos(vaz) + true_i[:, 1] * np.sin(vaz)
    N = -true_i[:, 0] * np.sin(vaz) + true_i[:, 1] * np.cos(vaz)
    wind_enu = np.column_stack([E, N, true_i[:, 2]])
    wf = smooth_to_frames(t_s, wind_enu, frame_t, fps, 60.0)

    p95 = max(float(np.percentile(np.sqrt((d_f ** 2).sum(axis=1)), 95)), 1e-3)
    K = float(np.clip(150.0 / p95, 1.0, MAX_EXAGGERATION))                             # a typical excursion of about 15 cm on screen, at most x10
    mean = wf.mean(axis=0)
    rnd = lambda a, n: [round(float(x), n) for x in a]
    return {
        "meta": {
            "start_utc": dt.datetime.fromtimestamp(t0, dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S"), "duration_s": duration, "fps": fps,
            "sonic": sonic, "coords": "instrument", "timing_offset_ms": offset_s * 1000.0, "highpass_hz": hp_hz, "motion_highpass_hz": disp_hp_hz,
            "boom": {"length_m": BOOM_TOTAL_M, "imu_from_clamp_m": IMU_FROM_CLAMP_M, "bearing_deg": BEARING_DEG},
            "mean_wind_enu": rnd(mean, 2), "mean_speed_ms": round(float(np.hypot(mean[0], mean[1])), 2),
            "mean_dir_from_deg": round(float((np.degrees(np.arctan2(-mean[0], -mean[1]))) % 360.0), 1),
            "disp_rms_mm": rnd(np.std(d_f, axis=0), 2), "disp_max_mm": round(float(np.abs(d_f).max()), 2),
            "tilt_rms_mrad": rnd(np.std(r_f, axis=0), 3), "imu_shaking_mms2": round(shaking, 1), "imu_gaps": imu_gaps,
            "split_hz": SPLIT_HZ, "sway_rms_mm": rnd(np.std(s_f, axis=0), 2), "pivot_rms_mm": rnd(np.std(h_f, axis=0)[1:], 2), "pivot_model_check": check,
            "model": "tower sways below %g Hz (the whole assembly translates); above it the boom and sonic pivot rigidly about the clamp" % SPLIT_HZ,
            "suggested_exaggeration": round(K, 1),
            "note": "disp: sonic centre, boom axes (x toward the head, y left, z up). wind: east/north/up, true wind (corrected). Motion shown: %.2g to 12 Hz." % disp_hp_hz,
        },
        "wE": rnd(wf[:, 0], 2), "wN": rnd(wf[:, 1], 2), "wU": rnd(wf[:, 2], 2),
        "dx": rnd(d_f[:, 0], 2), "dy": rnd(d_f[:, 1], 2), "dz": rnd(d_f[:, 2], 2),
        "sx": rnd(s_f[:, 0], 2), "sy": rnd(s_f[:, 1], 2), "sz": rnd(s_f[:, 2], 2), "fy": rnd(h_f[:, 1], 2), "fz": rnd(h_f[:, 2], 2),
    }


def main():
    ap = argparse.ArgumentParser(description="Write the animation file that boom_viewer.html plays.")
    ap.add_argument("--imu", nargs="+", required=True, help="AC001 text log(s)")
    ap.add_argument("--sonic-dir", required=True, help="folder with the sonic NetCDF files")
    ap.add_argument("--pattern", default="isfs_instrument_hr_*")
    ap.add_argument("--start", required=True, help='start of the clip, UTC, e.g. "2026-12-17 20:41:17"')
    ap.add_argument("--duration", type=float, default=60.0, help="seconds (default 60)")
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--out", default="clip.json")
    ap.add_argument("--sonic", default=AC.SONIC)
    ap.add_argument("--offset-ms", type=float, default=AC.OFFSET_MS)
    ap.add_argument("--highpass-hz", type=float, default=AC.HIGHPASS_HZ, help="for the platform velocity (default: %(default)s)")
    ap.add_argument("--disp-highpass-hz", type=float, default=0.25,
                    help="slowest motion shown (default %(default)s Hz). Below about 0.25 Hz the double integration is dominated by accelerometer tilt and offset errors")
    ap.add_argument("--lever-arm-in", type=float, nargs=3, default=list(AC.LEVER_ARM_IN))
    ap.add_argument("--tag", default="C")
    ap.add_argument("--imu-clock-hours", type=float, default=0.0)
    a = ap.parse_args()
    files = []
    for x in a.imu:
        files += sorted(glob.glob(x)) if any(c in x for c in "*?[") else [x]
    files = [f for f in files if os.path.isfile(f)]
    if not files:
        sys.exit("No IMU files found.")
    clip = build_clip(files, a.sonic_dir, a.pattern, a.sonic, parse_utc(a.start), a.duration, a.fps, a.offset_ms / 1000.0, a.highpass_hz,
                      np.array(a.lever_arm_in, float) * 0.0254, a.tag, a.imu_clock_hours, a.disp_highpass_hz)
    with open(a.out, "w") as fh:
        json.dump(clip, fh, separators=(",", ":"))
    m = clip["meta"]
    print("Wrote %s: %d frames at %d fps, %.0f kB" % (a.out, len(clip["wE"]), a.fps, os.path.getsize(a.out) / 1000.0))
    print("  mean wind %.1f m/s from %.0f deg | sonic-centre motion RMS x/y/z %s mm (max %.1f) | IMU shaking %.0f mm/s2 | suggested exaggeration x%.1f" % (
        m["mean_speed_ms"], m["mean_dir_from_deg"], m["disp_rms_mm"], m["disp_max_mm"], m["imu_shaking_mms2"], m["suggested_exaggeration"]))
    print("  tower sway (<%g Hz) RMS x/y/z %s mm | boom pivot (>%g Hz) RMS y/z %s mm" % (m["split_hz"], m["sway_rms_mm"], m["split_hz"], m["pivot_rms_mm"]))
    if m["pivot_model_check"]:
        c = m["pivot_model_check"]
        print("  pivot check, rotation per displacement at the IMU: yaw %.2f, pitch %.2f mrad/mm (rigid pivot %.2f, bending beam %.2f)" % (
            c["yaw_vs_lateral_mrad_per_mm"], c["pitch_vs_vertical_mrad_per_mm"], c["rigid_pivot_prediction"], c["bending_beam_prediction"]))
    if m["imu_gaps"]:
        print("  WARNING: %d IMU dropout(s) inside the clip; the motion is interpolated across them." % m["imu_gaps"])
    if m["imu_shaking_mms2"] < 20:
        print("  NOTE: the IMU is at its noise floor here (about 14 mm/s2); the motion in this clip is mostly sensor noise.")


if __name__ == "__main__":
    main()
