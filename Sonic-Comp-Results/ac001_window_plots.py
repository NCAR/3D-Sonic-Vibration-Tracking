#!/usr/bin/env python3
r"""
ac001_window_plots.py  -  one figure per 30-minute window: sonic RAW vs sonic CORRECTED for platform motion (IMU).

"Corrected" = the physical correction from ac001_sonic_study.py: the sonic's measured wind plus the velocity of its
measuring volume (integrated IMU acceleration + rotation rate x lever arm). Nothing is fitted to the wind.
Components are the sonic file's own: u (east), v (north), w (up) for geographic files; u, v, w along the sonic's axes for instrument-coordinate files.

PUT THIS FILE IN THE SAME FOLDER AS ac001_sonic_study.py (it reuses its loading, timing and correction code).

RUN (same inputs as the study script):
  python ac001_window_plots.py --imu AC001_20261217a.txt AC001_20261217b.txt --sonic-dir . --out window_plots

YOU GET (in --out)
  00_overview.png                one page for the whole record
  window_01_0000.png ...         one page per 30-minute window (name = window number and start time, UTC)
  all_windows.pdf                the overview and every window in one PDF, in time order

EACH WINDOW PAGE (--style middle, the default)
  row 1   the whole half hour: raw sonic wind (grey) and corrected (orange), 1-second averages (they overlap: the correction is tiny)
  row 2   what the correction added over the half hour (mm/s); the scale is printed above each panel
  row 3   the first 30 seconds of the window (1 to 10 Hz): sonic as recorded, after the physical correction, the platform motion added,
          and the part a data-learned fit would predict from the IMU (as in Figure 9 of the study)
  row 4   the spectra before and after the correction (physical and data-learned)
  row 5   the change in power at each frequency | wind fluctuation vs platform motion (like Figure 5) | the half hour in numbers
  footer  how the IMU axes sit on the tower (the heading used)
  --style simple instead shows only the strongest 60 seconds of the window, with the same bar chart and numbers
"""
import argparse
import glob
import os
import sys
import time

import numpy as np
from scipy import signal

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

try:
    import ac001_sonic_study as S
except ImportError:
    sys.exit("Put ac001_window_plots.py in the same folder as ac001_sonic_study.py (it uses that file).")

BAND = (0.2, 10.0)                       # Hz: the band used for 'wind RMS' and 'platform RMS' (same as Figure 5 of the study)
ZOOM_S = 60                              # seconds shown in the top two rows of the 'simple' style
SPEC_EDGES = np.geomspace(0.03, 10.0, 15)    # Hz: 14 log-spaced bands for the 'change in power' panel


def block_mean(x, k):
    n = len(x) // k * k
    return x[:n].reshape(-1, k).mean(axis=1)
def comp(D):
    """(name, label, colour) of the three wind components, with labels that follow the coordinate system of the sonic files."""
    lab = S.comp_labels(D["coords"])
    return tuple((c, lab[c], S.COL[c]) for c in "uvw")


def pct(a, b):
    return 100.0 * (b - a) / abs(a) if abs(a) > 1e-12 else float("nan")


def window_info(D, r, sos):
    """Raw and corrected wind for one window, the band-limited RMS values, and the 60 s with the strongest tower motion."""
    fs = D["fs"]
    s0, s1 = r["sl"]
    raw = {c: D["son"][c][s0:s1] for c in "uvw"}
    cor = {c: D["phys"]["corrected"][c][s0:s1] for c in "uvw"}
    stat = {c: D["corr"][c][s0:s1] for c in "uvw"}
    info = {"raw": raw, "cor": cor, "stat": stat, "wind_rms": {}, "plat_rms": {}, "spec_change": {}, "spec": {}}
    energy = np.zeros(s1 - s0)
    for c in "uvw":
        diff = cor[c] - raw[c]
        energy += diff ** 2
        info["wind_rms"][c] = 1000 * float(np.std(signal.sosfiltfilt(sos, raw[c])))
        info["plat_rms"][c] = 1000 * float(np.std(signal.sosfiltfilt(sos, diff)))
        f, pr = signal.welch(raw[c], fs=fs, nperseg=4096, detrend="linear")
        f, pc = signal.welch(cor[c], fs=fs, nperseg=4096, detrend="linear")
        ch = []
        for lo, hi in zip(SPEC_EDGES[:-1], SPEC_EDGES[1:]):
            m = (f >= lo) & (f < hi)
            ch.append(100.0 * (pc[m].sum() / pr[m].sum() - 1.0) if m.any() and pr[m].sum() > 0 else np.nan)
        info["spec_change"][c] = np.array(ch)
        f, ps = signal.welch(stat[c], fs=fs, nperseg=4096, detrend="linear")
        info["spec"][c] = (f, pr, pc, ps)
    nz = int(ZOOM_S * fs)
    cs = np.concatenate([[0.0], np.cumsum(energy)])
    z0 = int(np.argmax(cs[nz:] - cs[:-nz]))                              # start of the strongest 60 s
    info["zoom"] = (z0, z0 + nz)
    info["zoom_max_mms"] = 1000 * max(float(np.max(np.abs(cor[c][z0:z0 + nz] - raw[c][z0:z0 + nz]))) for c in "uvw")
    return info


def window_figure_simple(D, r, info, k, n_total, path):
    fs = D["fs"]
    s0, s1 = r["sl"]
    z0, z1 = info["zoom"]
    tz = np.arange(z1 - z0) / fs
    start = S.clock(r["start"], "%Y-%m-%d %H:%M")
    end = S.clock(r["start"] + (s1 - s0) / fs, "%H:%M")
    zstart = S.clock(r["start"] + z0 / fs, "%H:%M:%S")
    du, dt_ = pct(r["raw_ustar"], r["phys_ustar"]), pct(r["raw_tke"], r["phys_tke"])
    verdict = ("the wind signal is the same raw or corrected" if max(abs(du), abs(dt_)) < 1.0
               else "the correction is large enough here to look at closely")
    fig = plt.figure(figsize=(13, 9.6))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 0.75, 1.15], hspace=0.55, wspace=0.26, left=0.075, right=0.985, top=0.795, bottom=0.105)
    fig.suptitle("Window %d of %d    %s to %s UTC    mean wind %.1f m/s from %.0f°\n"
                 "Correcting for platform motion changes u* by %+.3f%% and TKE by %+.3f%%: %s"
                 % (k, n_total, start, end, r["U"], r["dir_from"], du, dt_, verdict), fontsize=13.5, fontweight="bold")
    lim_b = 1.15 * info["zoom_max_mms"]                                    # the middle row is scaled to this window's own strongest 60 s
    for j, (c, label, colr) in enumerate(comp(D)):
        raw, cor = info["raw"][c], info["cor"][c]
        mu = raw.mean()
        a = fig.add_subplot(gs[0, j])
        a.plot(tz, raw[z0:z1] - mu, color=S.COL["raw"], lw=2.6, alpha=0.75, label="raw sonic")
        a.plot(tz, cor[z0:z1] - mu, color=S.COL["phys"], lw=1.0, label="corrected for platform motion")
        a.set_title(label, color=colr)
        a.set_ylabel("wind fluctuation (m/s)" if j == 0 else "")
        a.set_xlim(0, ZOOM_S)
        if j == 0:
            h_, l_ = a.get_legend_handles_labels()
            fig.legend(h_, l_, loc="upper center", bbox_to_anchor=(0.5, 0.885), ncol=2, fontsize=10)
        b = fig.add_subplot(gs[1, j])
        b.plot(tz, 1000 * (cor[z0:z1] - raw[z0:z1]), color="#b03a2e", lw=0.9)
        b.axhline(0, color="0.3", lw=0.6)
        b.set_ylim(-lim_b, lim_b)
        b.set_xlim(0, ZOOM_S)
        b.set_xlabel("seconds (the 60 s from %s UTC)" % zstart)
        b.set_ylabel("added by the correction (mm/s)" if j == 0 else "")
        b.set_title("scale: ±%.0f mm/s" % lim_b, fontsize=9, color="0.4", fontweight="normal")
    # bottom left: wind vs platform motion for the half hour (as Figure 5)
    bar = fig.add_subplot(gs[2, :2])
    x = np.arange(3)
    wv = [info["wind_rms"][c] for c in "uvw"]
    pv = [info["plat_rms"][c] for c in "uvw"]
    bar.bar(x - 0.19, wv, 0.36, color="#a6a6a6", label="wind fluctuation the sonic measures")
    bar.bar(x + 0.19, pv, 0.36, color=S.COL["phys"], label="platform velocity at the sonic (from the IMU)")
    for xi, a_, b_ in zip(x, wv, pv):
        bar.text(xi - 0.19, a_ * 1.12, "%.0f" % a_, ha="center", fontsize=10)
        bar.text(xi + 0.19, b_ * 1.12, "%.1f" % b_, ha="center", fontsize=10)
    bar.set_yscale("log")
    bar.set_ylim(0.3, 40000)
    bar.set_xticks(x)
    bar.set_xticklabels([label for _, label, _ in comp(D)], fontsize=11)
    bar.set_ylabel("RMS speed, 0.2 to 10 Hz\n(mm/s, log scale)")
    bar.set_title("the whole half hour: the sonic's measuring volume moves a few mm/s, the wind it measures wiggles by hundreds", fontsize=10.5)
    bar.legend(loc="upper right", fontsize=9, ncol=1)
    # bottom right: statistics
    tb = fig.add_subplot(gs[2, 2])
    tb.axis("off")
    tb.set_title("the half hour in numbers", fontsize=11)
    lines = ["                 raw    corrected  change",
             "u* (m/s)      %7.4f   %7.4f   %+.3f%%" % (r["raw_ustar"], r["phys_ustar"], du),
             "TKE (m²/s²)   %7.4f   %7.4f   %+.3f%%" % (r["raw_tke"], r["phys_tke"], dt_),
             "w′T′ (K m/s)  %7.4f   %7.4f   %+.4f" % (r["raw_wtc"], r["phys_wtc"], r["phys_wtc"] - r["raw_wtc"]),
             "",
             "share of the wind variance that",
             "the platform motion accounts for:",
             "  u %.3f%%   v %.3f%%   w %.3f%%" % tuple(100 * (info["plat_rms"][c] / info["wind_rms"][c]) ** 2 for c in "uvw"),
             "",
             "IMU shaking (1 to 10 Hz): %.0f mm/s²" % (1000 * r["imu_rms_ms2"])]
    tb.text(0.0, 0.97, "\n".join(lines), family="monospace", fontsize=9.6, va="top", transform=tb.transAxes,
            bbox=dict(boxstyle="round", fc="#fafafa", ec="0.75"))
    foot = S.orientation_lines(D["heading"], D["phys"]["heading_source"], D["coords"])
    fig.text(0.075, 0.010, "\n".join(foot), fontsize=8.3, color="0.3")
    fig.savefig(path)
    return fig


def window_figure_middle(D, r, info, k, n_total, path):
    """The whole half hour, the first 30 seconds before/after, the spectra before/after, the change in power, wind vs platform motion, and the numbers."""
    fs = D["fs"]
    s0, s1 = r["sl"]
    nwin = (s1 - s0) / fs / 60.0
    kA, kB = int(round(fs)), max(int(round(fs / 4)), 1)
    start = S.clock(r["start"], "%Y-%m-%d %H:%M")
    end = S.clock(r["start"] + (s1 - s0) / fs, "%H:%M")
    du, dt_ = pct(r["raw_ustar"], r["phys_ustar"]), pct(r["raw_tke"], r["phys_tke"])
    verdict = ("the wind signal is the same raw or corrected" if max(abs(du), abs(dt_)) < 1.0
               else "the correction is large enough here to look at closely")
    lim_b = 1.15 * 1000 * max(float(np.max(np.abs(block_mean(info["cor"][c] - info["raw"][c], kB)))) for c in "uvw")
    ser = S.series_30s(D, s0)
    fig = plt.figure(figsize=(15, 18.6))
    gs = fig.add_gridspec(5, 3, height_ratios=[1.0, 0.8, 1.05, 1.0, 1.15], hspace=0.92, wspace=0.27, left=0.06, right=0.985, top=0.9, bottom=0.06)
    fig.suptitle("Window %d of %d    %s to %s UTC    mean wind %.1f m/s from %.0f°\n"
                 "Correcting for platform motion changes u* by %+.3f%% and TKE by %+.3f%%: %s"
                 % (k, n_total, start, end, r["U"], r["dir_from"], du, dt_, verdict), fontsize=13.5, fontweight="bold", y=0.988)
    comps = comp(D)
    # rows 1 and 2: the whole half hour
    for j, (c, label, colr) in enumerate(comps):
        raw, cor = info["raw"][c], info["cor"][c]
        mu = raw.mean()
        a = fig.add_subplot(gs[0, j])
        ra, ca = block_mean(raw, kA) - mu, block_mean(cor, kA) - mu
        xa = (np.arange(len(ra)) + 0.5) / 60.0
        a.plot(xa, ra, color=S.COL["raw"], lw=2.4, alpha=0.75, label="raw sonic")
        a.plot(xa, ca, color=S.COL["phys"], lw=0.9, label="corrected for platform motion")
        a.set_title(label, color=colr)
        a.set_xlim(0, nwin)
        a.set_ylabel("wind fluctuation (m/s)\n1-second averages" if j == 0 else "")
        a.text(0.02, 0.04, "wind RMS (0.2 to 10 Hz): %.0f mm/s" % info["wind_rms"][c], transform=a.transAxes, fontsize=9,
               bbox=dict(boxstyle="round", fc="white", ec="0.8"))
        if j == 0:
            h_, l_ = a.get_legend_handles_labels()
            fig.legend(h_, l_, loc="upper center", bbox_to_anchor=(0.5, 0.937), ncol=2, fontsize=10)
        b = fig.add_subplot(gs[1, j])
        diff = block_mean(cor - raw, kB)
        xb = (np.arange(len(diff)) + 0.5) * kB / fs / 60.0
        b.plot(xb, 1000 * diff, color="#b03a2e", lw=0.6)
        b.axhline(0, color="0.3", lw=0.6)
        b.set_ylim(-lim_b, lim_b)
        b.set_xlim(0, nwin)
        b.set_xlabel("minutes into the window")
        b.set_ylabel("added by the correction (mm/s)\n0.25-second averages" if j == 0 else "")
        b.set_title("scale: ±%.0f mm/s" % lim_b, fontsize=9, color="0.4", fontweight="normal")
        share = 100 * (info["plat_rms"][c] / info["wind_rms"][c]) ** 2
        b.text(0.02, 0.04, "correction RMS %.1f mm/s = %.3f%% of the wind variance" % (info["plat_rms"][c], share), transform=b.transAxes, fontsize=9,
               bbox=dict(boxstyle="round", fc="white", ec="0.8"))
    # row 3: the first 30 seconds of the window, before and after (as in the old time-series figure)
    ax3 = []
    for j, (c, label, colr) in enumerate(comps):
        a = fig.add_subplot(gs[2, j])
        S.plot_series_30s(a, ser, c, label, legend=False, compact=True)
        a.set_xlabel("seconds from %s UTC" % S.clock(ser["start"], "%H:%M:%S"))
        ax3.append(a)
    bb = ax3[0].get_position()
    fig.text(0.06, bb.y1 + 0.027, "The first 30 seconds of the window (1 to 10 Hz), before and after the correction", fontsize=11, fontweight="bold")
    h_, l_ = ax3[0].get_legend_handles_labels()
    fig.legend(h_, l_, loc="lower center", bbox_to_anchor=(0.5, bb.y1 + 0.003), ncol=4, fontsize=8.5)
    # row 4: spectra before and after
    for j, (c, label, colr) in enumerate(comps):
        a = fig.add_subplot(gs[3, j])
        f, pr, pc, ps = info["spec"][c]
        fcen, y0 = S.logbin(f[1:], f[1:] * pr[1:], 0.01, 25, 40)
        fcen, y1 = S.logbin(f[1:], f[1:] * pc[1:], 0.01, 25, 40)
        fcen, y2 = S.logbin(f[1:], f[1:] * ps[1:], 0.01, 25, 40)
        a.axvspan(1, 6, color=S.COL["shade"], alpha=0.5, lw=0)
        a.loglog(fcen, y0, color="0.6", lw=3.6, label="before (as recorded)")
        a.loglog(fcen, y1, color=S.COL["phys"], lw=1.4, label="after the physical correction")
        a.loglog(fcen, y2, color=S.COL["stat"], lw=1.4, ls="--", label="after the data-learned correction")
        a.set_title("spectrum of %s" % label, color=colr, fontsize=11)
        a.set_xlabel("frequency (Hz)")
        a.set_ylabel("f × power   ((m/s)²)" if j == 0 else "")
        if j == 0:
            a.legend(loc="lower left", fontsize=8)
    # row 5: change in power by frequency | wind vs platform motion | numbers
    sp = fig.add_subplot(gs[4, 0])
    fc = np.sqrt(SPEC_EDGES[:-1] * SPEC_EDGES[1:])
    for c, label, colr in comps:
        sp.plot(fc, info["spec_change"][c], "o-", color=colr, lw=1.5, ms=4, label=label)
    sp.axhline(0, color="0.3", lw=0.8)
    sp.set_xscale("log")
    sp.set_xlabel("frequency (Hz)")
    sp.set_ylabel("change in power, physical correction (%)")
    sp.set_title("where the physical correction changes the signal", fontsize=11)
    sp.legend(loc="best", fontsize=8.5)
    bar = fig.add_subplot(gs[4, 1])
    x = np.arange(3)
    wv = [info["wind_rms"][c] for c in "uvw"]
    pv = [info["plat_rms"][c] for c in "uvw"]
    bar.bar(x - 0.19, wv, 0.36, color="#a6a6a6", label="wind fluctuation")
    bar.bar(x + 0.19, pv, 0.36, color=S.COL["phys"], label="platform velocity (IMU)")
    for xi, a_, b_ in zip(x, wv, pv):
        bar.text(xi - 0.19, a_ * 1.12, "%.0f" % a_, ha="center", fontsize=9.5)
        bar.text(xi + 0.19, b_ * 1.12, "%.1f" % b_, ha="center", fontsize=9.5)
    bar.set_yscale("log")
    bar.set_ylim(0.3, 40000)
    bar.set_xticks(x)
    bar.set_xticklabels([label for _, label, _ in comps], fontsize=9)
    bar.set_ylabel("RMS speed, 0.2 to 10 Hz (mm/s, log)")
    bar.set_title("a few mm/s of motion vs hundreds of wind", fontsize=11)
    bar.legend(loc="upper right", fontsize=8.5)
    tb = fig.add_subplot(gs[4, 2])
    tb.axis("off")
    tb.set_title("the half hour in numbers", fontsize=11)
    lines = ["                 raw    corrected  change",
             "u* (m/s)      %7.4f   %7.4f   %+.3f%%" % (r["raw_ustar"], r["phys_ustar"], du),
             "TKE (m²/s²)   %7.4f   %7.4f   %+.3f%%" % (r["raw_tke"], r["phys_tke"], dt_),
             "w′T′ (K m/s)  %7.4f   %7.4f   %+.4f" % (r["raw_wtc"], r["phys_wtc"], r["phys_wtc"] - r["raw_wtc"]),
             "",
             "share of the wind variance that",
             "the platform motion accounts for:",
             "  u %.3f%%   v %.3f%%   w %.3f%%" % tuple(100 * (info["plat_rms"][c] / info["wind_rms"][c]) ** 2 for c in "uvw"),
             "",
             "IMU shaking (1 to 10 Hz): %.0f mm/s²" % (1000 * r["imu_rms_ms2"])]
    tb.text(0.0, 0.97, "\n".join(lines), family="monospace", fontsize=9.4, va="top", transform=tb.transAxes,
            bbox=dict(boxstyle="round", fc="#fafafa", ec="0.75"))
    foot = S.orientation_lines(D["heading"], D["phys"]["heading_source"], D["coords"])
    fig.text(0.06, 0.008, "\n".join(foot), fontsize=8.3, color="0.3")
    fig.savefig(path)
    return fig


def overview_figure(D, rows, infos, path):
    fs = D["fs"]
    ts = np.array([matplotlib.dates.date2num(S.dt.datetime.fromtimestamp(r["start"] + 900, S.UTC)) for r in rows])
    nwin_min = (rows[0]["sl"][1] - rows[0]["sl"][0]) / fs / 60
    fig, axs = plt.subplots(3, 1, figsize=(13, 10), sharex=True)
    ax = axs[0]
    ax.plot(ts, [r["raw_ustar"] for r in rows], "o", color=S.COL["raw"], ms=8, label="u*  raw")
    ax.plot(ts, [r["phys_ustar"] for r in rows], "x", color=S.COL["phys"], ms=7, mew=2, label="u*  corrected")
    ax.set_ylabel("friction velocity u* (m/s)")
    ax.set_title("u* in every window, raw vs corrected: the markers sit on top of each other")
    ax2 = ax.twinx()
    ax2.plot(ts, [r["U"] for r in rows], "-", color="#2471a3", lw=1.2, alpha=0.6, label="mean wind")
    ax2.set_ylabel("mean wind (m/s)", color="#2471a3")
    ax2.grid(False)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", ncol=3, fontsize=9)
    ax = axs[1]
    wd = 0.45 * nwin_min / 1440.0
    ax.bar(ts - wd / 2, [pct(r["raw_ustar"], r["phys_ustar"]) for r in rows], width=wd, color=S.COL["phys"], label="u*")
    ax.bar(ts + wd / 2, [pct(r["raw_tke"], r["phys_tke"]) for r in rows], width=wd, color=S.COL["stat"], label="TKE")
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_ylabel("change from the correction (%)")
    ax.set_title("how much the correction changes u* and TKE (note the scale)")
    ax.legend(loc="upper left", ncol=2, fontsize=9)
    ax = axs[2]
    for c, label, colr in comp(D):
        ax.plot(ts, [i["wind_rms"][c] for i in infos], "--", color=colr, lw=1.0, alpha=0.7)
        ax.plot(ts, [i["plat_rms"][c] for i in infos], "-", color=colr, lw=1.8, label=label)
    ax.set_yscale("log")
    ax.set_ylabel("RMS (mm/s), 0.2 to 10 Hz")
    ax.set_title("platform motion at the sonic (solid) vs the wind fluctuation it sits in (dashed)")
    ax.legend(loc="center right", ncol=3, fontsize=9)
    ax.xaxis.set_major_locator(matplotlib.dates.AutoDateLocator(minticks=6, maxticks=13))
    ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%H:%M"))
    ax.set_xlabel("window centre (UTC)")
    fig.suptitle("Raw vs corrected sonic wind, whole record (%d windows of %g minutes)" % (len(rows), nwin_min), fontsize=13.5, fontweight="bold")
    foot = S.orientation_lines(D["heading"], D["phys"]["heading_source"], D["coords"])
    fig.text(0.01, 0.004, "\n".join(foot), fontsize=8, color="0.3")
    fig.tight_layout(rect=(0, 0.045, 1, 1))
    fig.savefig(path)
    return fig


def main():
    ap = argparse.ArgumentParser(description="One raw-vs-corrected figure per 30-minute window.")
    ap.add_argument("--imu", nargs="+", required=True, help="AC001 text file(s) or a folder")
    ap.add_argument("--sonic-dir", required=True)
    ap.add_argument("--sonic-pattern", default=None)
    ap.add_argument("--out", default="window_plots")
    ap.add_argument("--sonic", default="auto")
    ap.add_argument("--profile", default="C")
    ap.add_argument("--imu-clock-hours", type=float, default=0.0)
    ap.add_argument("--imu-offset-s", type=float, default=None)
    ap.add_argument("--lever-arm", type=float, nargs=3, default=list(S.LEVER_ARM_IN), metavar=("X", "Y", "Z"))
    ap.add_argument("--lever-arm-units", choices=["m", "in"], default="in")
    ap.add_argument("--boom", nargs=3, default=list(S.BOOM))
    ap.add_argument("--heading", default=S.HEADING)
    ap.add_argument("--coords", choices=["auto", "geographic", "instrument"], default="auto")
    ap.add_argument("--style", choices=["middle", "simple"], default="middle", help="middle: whole half hour + spectra change; simple: strongest 60 s only")
    ap.add_argument("--phys-hp", type=float, default=0.1)
    ap.add_argument("--window-min", type=float, default=30.0)
    args = ap.parse_args()

    t_start = time.time()
    imu_files = S.list_imu_files(args.imu)
    sonic_files = S.find_sonic_files(args.sonic_dir, args.sonic_pattern)
    if not sonic_files:
        sys.exit("No sonic files found in %s (looked for %s)" % (args.sonic_dir, args.sonic_pattern or "isfs_*_hr_*.nc"))
    os.makedirs(args.out, exist_ok=True)
    try:
        D = S.prepare(args, imu_files, sonic_files)
    except MemoryError:
        sys.exit("Out of memory: use 64-bit Python, or run the two halves of the day separately.")
    S.say("Half-hour statistics ...")
    rows, cos, fco, spec, fsp = S.window_analysis(D, args)
    if not rows:
        sys.exit("No complete windows in this record.")
    fs = D["fs"]
    sos = signal.butter(4, [BAND[0], min(BAND[1], 0.45 * fs)], btype="band", fs=fs, output="sos")
    S.say("Preparing %d windows ..." % len(rows))
    infos = [window_info(D, r, sos) for r in rows]

    pdf = PdfPages(os.path.join(args.out, "all_windows.pdf"))
    S.say("Drawing the overview and the windows ...")
    fig = overview_figure(D, rows, infos, os.path.join(args.out, "00_overview.png"))
    pdf.savefig(fig)
    plt.close(fig)
    for k, (r, info) in enumerate(zip(rows, infos), 1):
        name = "window_%02d_%s.png" % (k, S.clock(r["start"], "%H%M"))
        page = window_figure_middle if args.style == "middle" else window_figure_simple
        fig = page(D, r, info, k, len(rows), os.path.join(args.out, name))
        pdf.savefig(fig)
        plt.close(fig)
        if k % 8 == 0 or k == len(rows):
            S.say("  %d of %d" % (k, len(rows)))
    pdf.close()
    S.say("Done in %.0f s. The overview, %d window pages and all_windows.pdf are in %s" % (time.time() - t_start, len(rows), args.out))


if __name__ == "__main__":
    main()
