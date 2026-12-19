# AC001 IMU on a CSAT3 sonic: 17 December 2026

**Question.** Does the tower's motion contaminate the sonic's wind, and is it worth correcting with the IMU?
**Answer.** No. Over 24 hours (30-minute mean wind 0.1 to 13.8 m/s) the correction changes u* by 0.005% in a typical half hour and 0.42% in the worst one.

**Note.**  Sonic-Comp-Results/ac001_apply_correction.py Is just the corrections application to a nCDF without plot generations.

## Setup

- **IMU:** AC001 (accelerometer + gyro, 60 samples/s) on the boom of the 32 m sonic. Two files, 24 h, 48 half-hour windows.
- **Sonic:** NCAR hourly files, 60 samples/s, **instrument coordinates** (the sonic's own u, v, w; not tilt-corrected).
- **Lever arm:** the sonic's measuring centre is 0.495 m ahead of the IMU along its x axis and 0.019 m below it: `r = (0.495, 0, −0.019) m`.
- **Axes** (fixed by the mounting; the IMU faces the sonic head, the sonic's +u points away from it):

| IMU | sonic |
|---|---|
| x | −u |
| y | −v |
| z | +w |

## The code

`ac001_sonic_study.py` does everything in order:

1. **Read the IMU** (`AC001,C,ax,ay,az,gx,gy,gz`, m/s² and rad/s) and put it on a steady clock (a straight-line fit of sample number against arrival time removes logger jitter).
2. **Read the sonic.** Drop samples its own diagnostic flags, fill small gaps, and check which sonic the IMU is on (the one sharing the most motion with it: 32 m).
3. **Measure the timing offset.** The IMU stamps are 626 ms late; line them up.
4. **Physical correction.** Add the platform's velocity to the wind (equations below).
5. **Data-learned correction.** A statistical fit from the IMU to the wind. A diagnostic only.
6. **Statistics** per 30-minute window: u*, TKE, heat flux, spectra, coherence.
7. **Write** Figures 1 to 9, `summary.txt`, `numbers.json`, `windows.csv`.

`ac001_window_plots.py` makes one page per half hour (48).

Run: `python ac001_sonic_study.py --imu AC001_20261217a.txt AC001_20261217b.txt --sonic-dir . --out figures`

## Equations

**Physical correction.** The sonic measures wind *relative to itself*, so a moving sonic reads `true wind − its own velocity`. Add that velocity back:

```
V      = ∫ a dt                 IMU acceleration integrated; only f ≥ 0.1 Hz kept
V_rot  = (ω − mean ω) × r       gyro rotation rate × lever arm
V_plat = V + V_rot              platform velocity at the sonic's measuring centre

(u_p, v_p, w_p) = (−V_plat,x ,  −V_plat,y ,  +V_plat,z)      into the sonic's axes
u_c = u + u_p ,  v_c = v + v_p ,  w_c = w + w_p
```

- The integral is done in the frequency domain, `V(f) = A(f) / (i·2π·f)`, and slow motion is dropped: a constant accelerometer error would otherwise drift without limit.
- The IMU is shifted by the timing offset first: `IMU(t) = IMU stamped at (t + 0.626 s)`.

**Is it big enough to matter?** Compare the sizes in the 0.2 to 10 Hz band, where the tower moves:

```
share = (RMS_platform / RMS_wind)²
```

**Turbulence statistics** (30-minute windows, horizontal axes turned into the mean wind):

```
u′ = u − mean(u)          (same for v′, w′, Tc′)
u′w′  = mean(u′ · w′)                      momentum flux
u*    = ((u′w′)² + (v′w′)²)^¼              friction velocity
TKE   = ½ (var u′ + var v′ + var w′)
w′Tc′ = mean(w′ · Tc′)                     heat flux (sonic temperature)
```

**Timing offset** (from the phase of the sonic–IMU cross-spectrum, where they are coherent):

```
phase(f) = −2π · f · τ         so   τ = −slope(phase vs f) / 2π
coherence γ²(f) = |S_xy|² / (S_xx · S_yy)         0 = unrelated, 1 = identical
```

**Data-learned correction** (a diagnostic, not used for the conclusion):

```
H(f) = (S_xx + λI)⁻¹ · S_xy       best filter from the six IMU channels to a wind component
corrected = measured − IFFT( H(f) · IMU(f) )       only where f ≥ 0.5 Hz and γ² ≥ 0.03
```

It is learned on the other hours and applied to the hour left out. It cannot tell tower motion that disturbs the sonic from wind that pushes the tower.

**Boom bound.** A uniform cantilever flexing in its first mode (1.83 m, clamp to sonic centre) could raise the platform velocity by at most **1.59×**.

**Wind direction** (plots only): `direction = atan2(−u, −v) + 267°`.

## The graphs

**Figure 1: `fig1_reynolds_decomposition`.** *Shows:* a 3-minute stretch of the windiest half hour (23:00, 13.8 m/s), split into mean + wiggle, then u′ × w′ averaged. *Look for:* the product leans negative: gusts arrive with downdrafts, and that average is the flux. *17 Dec:* this stretch −0.61 m²/s², whole half hour −0.32, so u* = 0.57 m/s.

**Figure 2: `fig2_conditions`.** *Shows:* wind speed, wind direction and IMU shaking (1 to 10 Hz, jolts left out) through the day. *Look for:* shaking follows the wind. *17 Dec:* wind 0.1 to 13.8 m/s, shaking 12 to 234 mm/s², r = 0.95. (Jolts are left out, so the shaking is a lower bound; the raw 5-minute peak was 667 mm/s².)

**Figure 3: `fig3_spectra`.** *Shows:* energy against frequency for the strongest half hours (mean 9.1 m/s), and the IMU's own spectra. *Look for:* the wind falls off with the −2/3 slope; each IMU axis has a resonance. *17 Dec:* S_w/S_u = 1.09 and S_v/S_u = 1.20 (isotropic turbulence gives 1.33, so the sonic reads slightly low there; unrelated to motion). IMU resonances 0.44, 2.59 and 4.38 Hz (x, y, z). The z resonance sits at 4.37 to 4.66 Hz and drops as the wind rises (r = −0.86).

**Figure 4: `fig4_coherence`.** *Shows:* how much of each sonic component moves together with an IMU axis, by frequency. *Look for:* below 0.5 Hz the wind pushes the tower (real turbulence, not contamination); only the part above 0.5 Hz could contaminate. *17 Dec:* u–IMU x 0.20 at 0.23 Hz, v–IMU y 0.14 at 2.99 Hz, w–IMU z 0.19 at 3.88 Hz (chance level 0.001, 2531 averages). Coherence says there is a link, not how big it is.

**Figure 5: `fig5_motion_size`.** *Shows:* wind fluctuation (grey), platform velocity (orange) and the motion the data-learned fit would need (hatched), on a log scale. *Look for:* orange is tiny next to grey; hatched is far above orange. *17 Dec:* wind 342 / 318 / 321 mm/s (u, v, w); platform 16.7 / 12.9 / 7.6 mm/s, which is 0.24%, 0.17% and 0.06% of the wind variance. The data-learned fit would need 82 / 232 / 73 mm/s, which is 5×, 18× and 10× the measured, far beyond what the boom could add (whisker, 1.6×).

**Figure 6: `fig6_flux_cospectrum_ogive`.** *Shows:* which frequencies carry the momentum flux (cospectrum) and the running total (ogive), raw and corrected. *Look for:* the curves overlap; the flux sits at slow time scales, not where the tower moves. *17 Dec:* only 4.0% of the flux is above 0.5 Hz. The correction changes u* by −0.005% (median) and 0.42% (worst half hour), TKE by +0.003% and 0.10%, and the heat flux by at most 0.0001 K m/s (typical size 0.025).

**Figure 7: `fig7_timing_offset`.** *Shows:* every timing estimate (sensor pair × half hour); coloured = kept, grey = rejected, red line = value used. *Look for:* the scatter. *17 Dec:* 31 of 192 estimates kept, median 626 ms, range 485 to 891 ms. The offset is only known to about ±200 ms. Trying 0 to 1.2 s on the windiest hour moves u* by no more than ±0.16%.

**Figure 8: `fig8_spectra_before_after`.** *Shows:* u, v, w spectra before and after each correction, with the % change underneath. *Look for:* the physical lines sit on the original. *17 Dec:* the physical correction changes power by at most 1.4% in any band (1 to 6 Hz: +1.0%, +0.3%, +0.3%). The data-learned one by up to 5.2% (1 to 6 Hz: −3.0%, −0.5%, −0.8%).

**Figure 9: `fig9_example_timeseries`.** *Shows:* the 30 seconds with the strongest motion (20:41:17), 1 to 10 Hz: sonic as recorded (grey), after the physical correction (blue), the platform motion added (green), and what the data-learned fit would remove (red). *Look for:* grey and blue overlap; green is nearly flat. *17 Dec:* platform motion 2.7 / 18.7 / 6.6 mm/s against sonic fluctuations of 336 / 290 / 281 mm/s; the data-learned fit would remove 18 / 94 / 42.

**Window pages: `window_NN_HHMM`** (48). Top to bottom: the half hour raw vs corrected; what the correction added; the first 30 seconds before and after (as Figure 9); spectra before and after; then the change in power by frequency, wind against platform motion (as Figure 5), and a table of u*, TKE and heat flux raw vs corrected.

## Conclusion

- The platform motion is **0.06 to 0.24%** of the wind variance. Corrected or not, the fluxes agree to well under 0.5%.
- The motion grows faster than the wind, but the windiest half hour was only 13.8 m/s, so nothing here reaches a level worth correcting.
- The data-learned correction should not be used: it would need 5 to 18 times more motion than the IMU measures, so mostly it removes real wind.
- Keep the IMU as a monitor; do not correct the sonic.

**Limits.** One day, one tower, winds up to 13.8 m/s. The sonic files are not tilt-corrected (the raw-versus-corrected comparison is unaffected). The timing offset is uncertain to about ±200 ms. The correction assumes the sonic moves rigidly with the IMU.
