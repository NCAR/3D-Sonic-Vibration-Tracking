# `ac001_sonic_study.py`: AC001 IMU vs sonic anemometer

One Python script that compares the AC001 IMU (accelerometer and gyro) with the CSAT3A sonic anemometer it is mounted on, and draws seven figures that answer one question: **is tower motion contaminating the sonic's wind measurement?**

It reads the files, lines up the two clocks, measures how big the platform motion really is, tests whether it changes the turbulence statistics and fluxes, and writes the figures plus a plain-language summary. For the background (what turbulence, flux, spectra and coherence mean, written for an electrical engineer) and the reading list, see `mini_paper_draft.md` in this folder.

## What is in this folder

| File | What it is |
|---|---|
| `ac001_sonic_study.py` | The script. Everything is inside it; it needs no other file from this project |
| `mini_paper_draft.md` | The starter paper: background, every figure explained, discussion, reading list |
| `ac001_window_plots.py` | Small add-on: one raw-vs-corrected figure for every 30-minute window (needs `ac001_sonic_study.py` in the same folder) |
| `window_plots_example_20261216/` | Example output of the add-on for the 16 December record |
| `figures/` | Output from the 16 December 2026 record (figures, `summary.txt`, `numbers.json`, `windows.csv`) |

## Install (once)

Python 3.9 or newer, 64-bit, then:

```
python -m pip install numpy scipy matplotlib
```

`netCDF4` is not needed. No display is needed either (the figures are drawn straight to files).

## Run it

Give it the IMU file and the folder with the sonic files. **Type it as one line.**

```
python ac001_sonic_study.py --imu "C:\path\AC001_20261217.txt" --sonic-dir "C:\path\Sonic" --out "C:\path\figures_24h"
```

* `--imu` can be one file, several files (joined in time order), a quoted wildcard, or a folder of `AC001*.txt` files. A record that crosses midnight is fine.
* **A day in two halves**, such as `AC001_20261217a.txt` and `AC001_20261217b.txt`: list both, or use a wildcard. The order you type them in does not matter, because they are sorted by the time stamps inside. A short gap between them (for example a logger restart) is fine.
  ```
  python ac001_sonic_study.py --imu "C:\path\AC001_20261217a.txt" "C:\path\AC001_20261217b.txt" --sonic-dir "C:\path\Sonic" --out "C:\path\figures_20261217"
  python ac001_sonic_study.py --imu "C:\path\AC001_20261217*.txt" --sonic-dir "C:\path\Sonic" --out "C:\path\figures_20261217"
  ```
* **Do not point `--imu` at a folder that holds other days.** A folder means every `AC001*.txt` file in it, and files from different days would be joined into one record.
* `--sonic-dir` is the folder holding the sonic NetCDF files, found by name whatever the product (`isfs_instrument_hr_20261217_000000.nc`, `isfs_qc_tiltcor_hr_20261217_00.nc`, ...; the `.nc` may be missing). If the folder holds more than one product it uses the one with the most files (the instrument-coordinate one if they tie) and tells you; give `--sonic-pattern` to choose another. It picks the hours that overlap the IMU record and ignores the rest, and it works out **which sonic** the IMU is attached to by finding the one that shares the most with it.
* `--out` is where the results go (default: a `figures` folder next to where you run it).
* If your shell does not understand `^` or a backslash at the end of a line, that is why it is one line. If your shell uses Unix-style paths for the C drive, write the paths that way (for example `/drives/c/Users/...`).

## What you need as input

**The IMU file** is the text written by NIDAS `data_dump -A`. Each data line looks like this (the literal `\r\n` at the end is part of the text):

```
2026 12 16 12:00:00.0141       0   2,4300      44 AC001,C,0.03,0.04,-0.32,0.006,0.000,0.002\r\n
```

That is date, time, then the message: sensor ID, profile tag `C`, three accelerations (m/s²), three rotation rates (rad/s). Status lines (`...,STAT,...`) and header lines are skipped. The log's clock is assumed to be UTC; if it is not, see `--imu-clock-hours`.

**The sonic files** are the hourly high-rate NCAR/ISFS NetCDF files (60 samples/s, winds in geographic coordinates: +u east, +v north, +w up, already tilt-corrected). Plain `scipy` reads them.

## What you get

| File | The question it answers |
|---|---|
| `fig1_reynolds_decomposition.png` | What are turbulence and a flux? (teaching figure on your real data) |
| `fig2_conditions.png` | What was the wind doing, and did the mount shake harder when it blew harder? |
| `fig3_spectra.png` | Where does the energy sit in frequency? Where does the mount resonate? Does the sonic pass the 4/3 isotropy test? |
| `fig4_coherence.png` | At which frequencies do the sonic and the IMU move together? |
| `fig5_motion_size.png` | Is the tower motion big enough to matter? (log scale: platform velocity vs wind fluctuation) |
| `fig6_flux_cospectrum_ogive.png` | Does correcting the motion change the momentum flux? |
| `fig7_timing_offset.png` | (Appendix) How late are the IMU time stamps? |
| `fig8_spectra_before_after.png` | What do the wind spectra look like before and after the correction? (physical and data-learned, with the % change below) |
| `fig9_example_timeseries.png` | What does the correction do to a 30-second stretch with strong platform motion? (sonic as recorded, the part a data-learned fit predicts from the IMU, after the physical correction, the platform motion added) |
| `summary.txt` | Every number, and a one-line verdict |
| `numbers.json`, `windows.csv` | The same numbers for scripts, and a table by half hour |

`summary.txt` also has an **Orientation** line that states how the IMU axes sit on the tower (the heading used and where it came from), so you can check it on every run: with the head facing south it reads IMU +x = south = sonic −u, and IMU −x = sonic +u (north).

The last lines of `summary.txt` say whether tower motion matters. Example from the 16 December record:

```
Platform velocity at the sonic centre:  u 5.5, v 5.5, w 3.2 mm/s   (share of wind variance: u 0.049%, v 0.074%, w 0.021%)
Share of the momentum flux carried above 0.5 Hz: 3.0%
VERDICT: tower motion is negligible for these data (under 0.5% of the wind variance, under 1% effect on u*).
```

The verdict is "negligible" when the platform motion is under 0.5% of the wind variance and changes the friction velocity by under 1% in every half hour. Otherwise it says motion **may matter**; then look at Figures 5 and 6.

## Raw vs corrected, one figure per 30-minute window (`ac001_window_plots.py`)

Takes the same inputs and options as the study script (put both files in one folder) and draws the sonic wind **raw** and **corrected for platform motion** for every half hour of the record:

```
python ac001_window_plots.py --imu AC001_20261217a.txt AC001_20261217b.txt --sonic-dir . --out window_plots_20261217
```

It writes `00_overview.png` (u* raw vs corrected, the % change in u* and TKE, platform motion vs wind for the whole record), one `window_NN_HHMM.png` per window, and `all_windows.pdf` with everything in order. Each window page (the default `--style middle`) shows, in the same axes as the study figures (u east, v north, w up; or the sonic's own axes for instrument-coordinate files): (1) the whole half hour, raw (grey) and corrected (orange); (2) what the correction added over the half hour, in mm/s (the scale is printed above each panel); (3) **the first 30 seconds of the window (1 to 10 Hz)**, as in the study's Figure 9: the sonic as recorded, the part a data-learned fit predicts from the IMU, the wind after the physical correction, and the platform motion the physical correction adds; (4) **the spectra before and after** the correction (physical and data-learned); (5) the change in power at each frequency, wind fluctuation against platform motion (like Figure 5), and a small table of u*, TKE and heat flux raw vs corrected. The footer states how the IMU axes sit on the tower. `--style simple` shows only the 60 seconds of each window with the strongest tower motion instead. "Corrected" means the physical correction, with nothing fitted to the wind; the data-learned fit is a diagnostic. A 24-hour record takes about 4 to 5 minutes.

## Geographic or instrument-coordinate sonic files

The script handles both and **detects which one you gave it** from the sonic file's own marker (the global attribute `wind3d_horiz_coordinates`: `geographic` or `instrument`). It prints the result at the start (`the sonic winds are in ... coordinates`) and in `summary.txt`.

* **Instrument-coordinate files** (the sonic's own axes): the IMU motion goes straight into those axes with the fixed relation **IMU x = sonic −u, IMU y = sonic −v, IMU z = sonic +w** (set once as `IMU_TO_SONIC` at the top of the script). The IMU and the sonic are fixed together and turned 180° about the vertical, so no heading is needed for the correction, and nothing is read from the file for it.
* **Geographic files** (u east, v north): the IMU motion is turned into east, north and up using the heading, the bearing of IMU +x = the file's `rotate_degrees` minus 90 = 177° (south).
* **Wind directions in instrument files** are converted to compass bearings with NCAR's rotation (`Dirgeo = Dirinst + Vaz`). `Vaz` is the `rotate_degrees` of the instrument file if it has one, otherwise the one in a geographic NCAR file for the same sonic in the same folder, otherwise the built-in 267° of this sonic; the script says which. It is used **only** for wind directions, never for the correction.
* If a file carries no marker the script stops and asks for `--coords geographic` or `--coords instrument`. If you give `--coords` and it disagrees with the file, it warns.
* Checked by turning six of the 16 December geographic files into instrument-coordinate files with NCAR's formula: with the same timing offset the corrected winds agree to 5×10⁻⁷ m/s after rotating back, and the half-hour table agrees. The timing-offset estimate can differ by a few milliseconds between the two kinds (0.626 vs 0.620 s there).
* Instrument-coordinate files are normally **not tilt-corrected**, so absolute u*, w′T′ and TKE will not match NCAR's tilt-corrected product. The raw-vs-corrected comparison is unaffected, because both are computed the same way.

## Options

All are optional except `--imu` and `--sonic-dir`.

| Option | Default | What it does |
|---|---|---|
| `--out` | `figures` | Output folder |
| `--sonic` | `auto` | Which sonic, for example `32m_tt`; `auto` finds the one the IMU is on |
| `--sonic-pattern` | automatic | File name pattern of the sonic files, for example `isfs_instrument_hr_*.nc`; by default `isfs_*_hr_*` of any product is found |
| `--profile` | `C` | IMU profile: `C` = 60 Hz chip profile, `R` = 120 Hz raw profile |
| `--imu-clock-hours` | 0 | Hours the IMU log clock is **ahead** of UTC, if it logs local time |
| `--imu-offset-s` | measured | Use this timing offset (seconds the IMU stamps are late) instead of measuring it |
| `--lever-arm X Y Z` | built in | Vector from the IMU to the centre of the sonic's measuring volume, in the IMU's axes |
| `--lever-arm-units` | `in` | `in` or `m` |
| `--boom TOTAL CLAMPED TIP_TO_CENTRE` | built in | Boom length, the part clamped in the tower, free end to the sonic centre (units: `m`, `cm`, `mm`, `in`) |
| `--coords` | `auto` | `geographic` or `instrument`; `auto` reads it from the sonic files |
| `--heading` | `file-90` | Bearing of the IMU's +x axis: `file` (the sonic file's `rotate_degrees`), `file+90`, `file-90`, `auto`, or degrees |
| `--phys-hp` | 0.1 | Motion slower than this (Hz) is ignored when integrating the IMU acceleration |
| `--window-min` | 30 | Length of the turbulence-statistics windows, in minutes |

## The mount is built in

The geometry of this installation sits at the top of the script. Change it there if the mount changes:

```
LEVER_ARM_IN = (19.5, 0.0, -0.75)   # IMU to the sonic's measuring centre, inches: 19.5 in ahead along +x, 0.75 in below
BOOM = ("1.5m", "8in", "21in")      # boom length, clamped in the tower, free end to the sonic centre
HEADING = "file-90"                 # the sonic file's rotate_degrees minus 90: the head faces south
```

The IMU's x axis points toward the sonic head, y to the left, z up. The CSAT3's own +x (reported as u) points back toward the arm, so the IMU's x and y are the reverse of the sonic's; z is shared.

## What it does

1. **Reads** the IMU and builds a clean time base (the logger's arrival stamps are jittery; a straight line through sample number versus time fixes that).
2. **Chooses the sonic** that shares the most with the IMU during the shakiest stretches, and loads the overlapping hours using NCAR's time-tag convention.
3. **Measures the timing offset** between the two from the slope of the cross-spectral phase (a pure delay makes phase grow linearly with frequency), keeps only trustworthy estimates, and removes it.
4. **Physical correction.** Integrates the IMU acceleration (keeping motion faster than 0.1 Hz), adds gyro rate cross lever arm, rotates into geographic axes, and adds the result to the sonic wind. Nothing is fitted.
5. **Data-learned correction (a diagnostic).** For each frequency, finds the filter that best predicts the sonic from the six IMU channels, learned on the other hours and applied to the hour left out. It cannot tell tower-to-sonic contamination from wind-to-tower loading, so read it as a diagnostic.
6. **Statistics** in 30-minute windows (axes turned along the mean wind): variances, TKE, momentum flux, friction velocity u*, heat flux; cospectra and ogives; spectra; coherence.

## Assumptions and limits

* The IMU log clock is UTC.
* The sonic head moves rigidly with the IMU. The IMU sits at the root of the 21 in section that carries the head, so it cannot see the head flexing on its own arm.
* The IMU gives linear acceleration with gravity already removed by its own chip. The tilt part of the standard motion correction is therefore not applied.
* The boom bound uses a simple uniform-cantilever first-mode model: a rough ceiling, not a prediction for your exact boom.
* Windows with very large turbulence energy for their mean wind may be non-stationary. Standard flux quality tests are not applied here.
* Over 24 hours the stability of the air changes between day and night, which changes the shape of the spectra and cospectra. Figures 3 and 6 average windows of different stability.

## Speed and memory

Measured: 5.3 hours took about 30 seconds; an 18-hour test took about 80 seconds and a peak of 1.1 GB. A 24-hour record should take about 2 minutes and 1.5 GB (an estimate from that test). Use 64-bit Python. If memory is tight, run the two halves of a day as two separate runs (one `--imu` file each); each needs about 0.8 GB.

## If something goes wrong

| Message | What to do |
|---|---|
| `No IMU text file found for --imu ...` | Check the path or folder name; put quotes around paths with spaces |
| `No 'C' data lines found in ...` | Wrong `--profile`, or the file is not `data_dump -A` text |
| `No sonic files matching ... in ...` | Check `--sonic-dir` and `--sonic-pattern` |
| `No sonic file overlaps the IMU time span` | The dates or the IMU clock do not match the sonic files; try `--imu-clock-hours` |
| `Sonic '...' not found. Available: ...` | Use one of the listed names with `--sonic`, or leave it on `auto` |
| `Fewer than two complete windows` | The record is shorter than about an hour; use a longer file |
| `too little coherent signal to measure it: using 0 ms` | Light wind, so the tower hardly moved. Give `--imu-offset-s 0.626` (the value measured on 16 Dec) or a value from a windier day |
| `the sonic file has no rotate_degrees: estimating the heading` | The sonic files do not carry the angle. Give `--heading` in degrees (the IMU +x bearing); the horizontal results change by well under 1% for any heading |
| `Out of memory` / `MemoryError` | Check that Python is 64-bit: `python -c "import struct; print(struct.calcsize('P')*8)"` must print 64. Close other programs. In WSL, check `free -h`; WSL2 limits memory by default, and you can raise it with `memory=8GB` under `[wsl2]` in `C:\Users\<you>\.wslconfig`, then run `wsl --shutdown`. Or run the two halves separately |

## Related files

`mini_paper_draft.md` (the explanation and the reading list) and, in the parent folder, the older two-script version and its README, which this script replaces.
