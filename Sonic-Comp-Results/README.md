<!--
REFERENCE DRAFT v0.2 (methods-first). Conventions for anyone (human or Claude) editing:
  [@key]   citation -> references/references.yaml (cite only verified: yes|partial, only for the `supports` text)
  [Cnn]    claim id -> claims/claim_register.yaml
  Eq. (n)  each equation carries its origin: [cited], [standard], or [derived here]; nothing is claimed as novel
  {file}   numbers come from results/<file>
Data: 17 Dec 2026 UTC only (16 Dec excluded by the operator).
-->

# Measuring and correcting tower and boom motion in sonic-anemometer data with a low-cost IMU: a step-by-step method, with an application to a 32 m guyed tower

*Working title. Authors, affiliations, acknowledgements: to be added.*

## Abstract

This note sets out, equation by equation, how to estimate the motion of a sonic anemometer from an inertial measurement unit (IMU) mounted next to it, how to remove that motion from the measured wind, how to time-align the two instruments, and how to decide whether the correction matters for fluxes. The correction is the rigid-body moving-platform method used on ships and buoys [@edson1998; @miller2008], here with the sonic's own rotation written as a small-angle term. Two uncertainty tools are given: a one-at-a-time sensitivity test and an upper bound, derived here from standard spectral results, that holds for any time delay, sign or alignment error. A procedure for tracing the time-stamp chain of both instruments is also given. As a worked example, a CSAT3A sonic on a boom at 32 m on a guyed tower with a BNO055-based IMU was analysed for 24 h. The correction changed friction velocity by at most 0.22 % and turbulent kinetic energy by at most 0.13 % (at most 0.75 % and 0.22 % over all sensitivity variants), and the IMU–sonic delay was 0.60 s, caused by the data processing rather than by the clocks.

## 1 Why and when to use this

Sonic anemometers measure the wind *relative to themselves*. If the instrument moves, its motion appears in the measured wind. Ship and buoy studies correct for this routinely [@edson1998; @miller2008; @brooks2008], and IMU-based correction has been used on moorings [@kilcher2017]. Fluctuating platform velocity can also bias the tilt correction on ships under way [@landwehr2015], and motion-scale biases can remain after correction from time-varying flow distortion [@prytherch2015]. On land towers motion is usually assumed negligible; vibration of tower and arms has been linked to a few-percent underestimate of sonic-temperature variance and sensible-heat flux on a 62 m tower [@gao2024]. The method below answers, for a given installation: *how large is the motion, how much does it change the fluxes, and is a correction worth applying?* [C01–C05]

## 2 What you need

| Item | Why | In the worked example |
|---|---|---|
| Sonic anemometer, high-rate (≥ 20 Hz) | the wind | CSAT3A + EC100, 60 Hz output, 20 Hz filter bandwidth |
| IMU with 3-axis accelerometer and 3-axis gyro, rigidly on the sonic mount | platform motion | AC001: Pico 2 + BNO055 (NDOF fusion), 60 Hz linear acceleration (gravity removed by the chip) + angular rate [@bosch_bno055] |
| Mounting rotation between IMU and sonic axes (matrix **S**) | put both in one frame | IMU x = −u, y = −v, z = +w |
| Lever arm **r** from the IMU to the centre of the sonic measuring volume, in IMU axes | rotation of the sonic about the IMU | (0.495, 0, −0.019) m |
| Time stamps of both instruments and how they were made | time alignment | NIDAS DSMs, GPS-PPS clocks [@nidas_timetags] |
| Ideally: a second sonic on the same structure at another height | control | 12 m and 7 m sonics on the same tower |

Operator-reported installation details of the example: 32 m on a 106 ft guyed, galvanised-steel, four-section telescoping tower (no drawings; guy tension 70–100 lb); 1.5 m aluminium box-tube boom, 1.5 in outer and 1.24 in inner square (wall 3.3 mm), 8 in clamped; CNC aluminium mount carrying the sonic (sonic + mount 1.25 kg without cable), an EC150 gas analyser in parallel (2.0 kg with cable; centre of mass 8 in beyond the tube end, 2 in to one side) and a quad-disk assembly (1.2 lb; 16 in beyond the tube end, 8 in to the other side), all at the sonic's height: 3.79 kg in total. The instrument cables run along the underside of the boom as a stiff bundle, zip-tied about every 10 in. [C06–C08, C14, C53]

## 3 Equations

Notation: bold = 3-vector in **sonic instrument axes** (u, v, w) unless stated; subscript *i* = IMU axes; ⟨ ⟩ = 30-min average; primes = deviation from the window mean; *f* = frequency.

### 3.1 Frames

**Eq. (1)** IMU axes to sonic axes [standard]

  **x** = **S** **x**ᵢ ,  **S** a proper rotation (det **S** = +1). Example: **S** = diag(−1, −1, +1).

Measure **S** at installation. A sign error here reverses the correction; test it (Section 4, step 5).

### 3.2 What the sonic measures and the correction

**Eq. (2)** Measured relative wind [cited: @edson1998]

  **u**ₒ = **R**ᵀ (**U** − **v**ₚ)

**U** is the true wind, **v**ₚ the velocity of the measuring volume and **R** the rotation of the sonic body from its mean orientation.

**Eq. (3)** Small rotation [standard]

  **R** ≈ **I** + [**θ**]ₓ  for a small rotation vector **θ** (radians), where [**θ**]ₓ**a** = **θ** × **a**.

**Eq. (4)** Corrected wind [Eq. 2–3; linearisation derived here]

  **U** ≈ **u**ₒ + **v**ₚ + **θ** × **Ū**

Dropping second-order terms leaves a residual of order |θ|²·|U|; a numerical check with exact rotations gave 3×10⁻⁸ m/s at |θ| = 10⁻⁴ rad. **θ** × **Ū** is the *attitude term*. [C19–C20]

**Eq. (5)** Platform velocity at the sonic [cited: @edson1998]

  **v**ₚ = **S** ( ∫ **a**ᵢ dt + **ω**ᵢ × **r**ᵢ )

**a**ᵢ is the IMU acceleration *with gravity removed*, **ω**ᵢ the angular rate and **r**ᵢ the lever arm. If your IMU gives only raw acceleration, gravity must be removed with an attitude estimate first; this is not covered here. Because **v**ₚ is *measured* at the mount, it contains every source of motion at once (tower sway, boom bending, anything else), and the correction needs no structural model. [C53]

**Eq. (6)** Sonic rotation [standard]

  **θ** = **S** ∫ **ω**ᵢ dt

### 3.3 Integration in the frequency domain

**Eq. (7)** Integration with a high-pass [standard; filter choice this work]

  V(f) = H(f) A(f) / (i 2π f),  |H(f)| = [1 + (f_c / f)⁸]^(−1/2),  H(0) = 0

A(f) is the Fourier transform of one acceleration (or angular-rate) component after removing its mean, tapering 5 % at each end (Tukey window, α = 0.1) and zero-padding to at least twice its length. *f_c* = 0.1 Hz here. Process 30-min windows with 120 s of extra data on each side and keep only the centre. An ideal ("brick-wall") cut-off rings; the smooth fourth-order shape avoids that. Angular rate: remove the record mean (gyro bias) first. Motion slower than *f_c* is not measured. [C21–C22]

### 3.4 Time alignment

**Eq. (8)** Regular IMU time axis [standard; cf. @nidas_timetags]

  t_k = t₀ + k Δt,  fitted by least squares to the arrival times, then moved down to the 1st percentile of the residuals

Serial time tags are arrival times and are never early [@nidas_timetags]; the lower envelope approximates the smallest latency. [C15, C17–C18]

**Eq. (9)** Delay applied to the IMU [this work]

  **v**ₚ(t) = **ṽ**ₚ(t + τ)

**ṽ**ₚ is indexed by the IMU time axis; τ > 0 means the IMU stamps are late. Use a cubic spline, and keep at least 10 s of IMU data beyond each window so the spline never extrapolates.

**Eq. (10)** Delay from the time-stamp chain [derived here]

  τ = (t_raw − t_prod) − D_filter + (ε_IMU − ε_sonic)

- t_raw − t_prod: shift the processing applied to the sonic time stamps, measured by cross-correlating raw records with the product.
- D_filter: documented sonic filter delay; for the EC100, constant within the passband and 200 ms at the 20 Hz setting [@campbell_irgason].
- ε: serial and processing latencies of the two paths.

Check first that both data systems' clocks agree (Section 4, step 2). [C28, C47–C51]

### 3.5 Coordinates and fluxes

**Eq. (11)** Planar fit [cited: @wilczak2001]

  w̄ = b₀ + b₁ ū + b₂ v̄

Fitted over all 30-min means with mean wind above 1 m/s. Unit normal **k** = (−b₁, −b₂, 1)/|·|; **j** = **k** × (1,0,0)/|·|; **i** = **j** × **k**; **P** = [**i**; **j**; **k**].

**Eq. (12)** Streamwise yaw per window [standard]

  (c, s) = (ū_P, v̄_P)/√(ū_P² + v̄_P²),  **R**_z = [[c, s, 0], [−s, c, 0], [0, 0, 1]],  **x** ← **R**_z **P** **x**

Use the *same* rotation before and after the correction so that only the motion differs. [C23]

**Eq. (13)** Statistics [standard; @kaimal1994]

  u\* = (⟨u′w′⟩² + ⟨v′w′⟩²)^(1/4),  TKE = ½(σᵤ² + σᵥ² + σ_w²),  ⟨w′T_c′⟩

⟨w′T_c′⟩ is the sonic-temperature flux. Converting it to sensible heat needs the Schotanus correction [@schotanus1983], not applied here. Quality tests [@foken1996] were not applied either. [C24]

**Eq. (14)** Effect of the correction [this work]

  Δu\*/u\* = u\*_corr/u\*_raw − 1,  likewise for TKE;  Δ⟨w′T_c′⟩ absolute

**Eq. (15)** Where a covariance change comes from [standard]

  Δ⟨x′z′⟩ = ⟨x′ p_z⟩ + ⟨p_x z′⟩ + ⟨p_x p_z⟩,  with **p** the added motion terms of Eq. (4)

### 3.6 Spectra, coherence and gain

**Eq. (16)** Spectral estimates [cited: @welch1967; @carter1973]

Welch, Hann window, 4096 samples (68 s at 60 Hz), 50 % overlap; 16 384 samples for cospectra.

  γ²(f) = |S_xy|² / (S_xx S_yy)

**Eq. (17)** Effective number of averages and 95 % chance level [derived here from window overlap; cf. @welch1967, @carter1973]

  n_d = 9K/11 for K Hann segments with 50 % overlap,  γ²₉₅ = 1 − 0.05^(1/(n_d − 1))

Using K instead of n_d overstates significance. [C27]

**Eq. (18)** Gain test: is the coherence contamination or wind forcing? [this work]

  G(f) = |S_xy(f)| / S_yy(f),  x = sonic component, y = the same component of **v**ₚ

If the sonic–IMU coherence comes from the sonic seeing its own motion, G ≈ 1. If G ≫ 1, the coherent part is mostly wind driving the structure. In that case the cross-spectral phase does not give the time delay.

**Eq. (19)** Spectral prominence [this work]

  P(f₀) = mean S in f₀ ± 0.12 Hz ÷ √(mean S in [f₀ − 0.5, f₀ − 0.25] · mean S in [f₀ + 0.25, f₀ + 0.5])

P = 1 means no feature at f₀.

**Eq. (20)** Band variance share [this work]

  share = σ²(**v**ₚ, band) / σ²(sonic, band)

The band (0.2–10 Hz) is taken with a zero-phase fourth-order Butterworth band-pass.

### 3.7 Uncertainty

**Eq. (21)** Bound for any delay, sign or alignment [derived here from Cauchy–Schwarz and the shift theorem]

  |⟨x, p(t − τ)⟩| ≤ ∫ |S_xp(f)| df,  |S_xp| = (Σⱼ |S_x pⱼ|²)^(1/2)

A time shift changes only the phase of a cross-spectrum, never its modulus. So, for any τ, any sign and any norm-preserving rotation of **p**, with B_x = ∫ |S_xp| df and Σσ²ₚ the total motion variance:

  B_uw = B_u + B_w + ½Σσ²ₚ,  |Δu\*|/u\* ≤ ½ √(B_uw² + B_vw²) / √(⟨u′w′⟩² + ⟨v′w′⟩²)

  |ΔTKE|/TKE ≤ ½ [2(B_u + B_v + B_w) + Σσ²ₚ] / TKE,  |Δ⟨w′T_c′⟩| ≤ B_T

The measured S_xp includes wind forcing, so the bound is conservative. It assumes the IMU amplitude is right. [C26]

**Eq. (22)** Sensitivity envelope [this work]

Vary one input at a time and recompute Eq. (14): delay, *f_c* and filter shape, IMU scale, a small rotation of **p** about each axis, lever arm, attitude term on/off/doubled, rotation term off, and reversed sign. Report the largest |Δ|. [C25, C45]

### 3.8 Supporting estimates

**Eq. (23)** First bending mode of a boom with a tip mass [cited: @blevins1979; effective-mass factor @irvine2010]

  I = (b⁴ − h⁴)/12,  k = E I / (L³/3 + L²a + L a²),  f₁ = (1/2π) √( k / (M + 0.2235 m′L) )

b and h are the outer and inner square sizes; L is the free length; the mass M acts at distance a beyond the tube end; m′ is the tube mass per length. This is an estimate only. It assumes a bare tube on a fixed clamp. It ignores head rotary inertia and joint compliance, which lower f₁; motion of the tower at the clamp, which couples the boom to the tower modes; and the cable bundle, whose mass lowers f₁ and whose stiffness raises it. Use Eqs. (23)–(25) only to help identify peaks, never in the correction. [C31, C53]

**Eq. (24)** Several masses on a rigid extension of the boom [derived here from the beam formulas of Eq. 23]

  δ(aᵢ, aⱼ) = [L³/3 + L²(aᵢ + aⱼ)/2 + L aᵢ aⱼ] / (E I),  f₁ = 1 / (2π √λ_max(**M**^½ **F** **M**^½))

**F** is the flexibility matrix δ(aᵢ, aⱼ) between the mass positions aᵢ (measured beyond the tube end). **M** = diag(mᵢ), including 0.2235 m′L at the tube end. The same f₁ applies vertically and horizontally for a square tube.

**Eq. (25)** Torsion of the boom [standard thin-walled tube formulas]

  J_t = 4 A_m² t / p_m,  k_t = G J_t / L,  f_t = (1/2π) √( k_t / Σ mᵢ yᵢ² )

A_m and p_m are the area and perimeter enclosed by the wall mid-line, t the wall thickness, and yᵢ the sideways offsets of the masses. Leaving out the sonic's own polar inertia makes f_t an upper value.

**Eq. (26)** Wind-speed scaling [standard]

  RMS = c Uⁿ, fitted in log–log, with a 95 % bootstrap interval for n

## 4 Procedure (with a check at every step)

1. **Read the data and check completeness.** Count samples, gaps and flags per hour for every instrument. *Example:* 5 184 000 sonic samples per height (0.015 % flagged); 5 184 245 IMU samples at 60.00285 Hz with no gap over 0.1 s. [C09, C17]
2. **Check the clocks.** Find each data system's clock-discipline record; NIDAS stores chrony tracking in the raw archive (sample id 18). Accept if all offsets are ≪ 1 ms. *Example:* all three DSMs locked to GPS PPS (stratum 1), maximum |offset| 10 µs. [C47]
3. **Trace the time stamps.** Product sample times follow the ISFS convention t = base_time + time_i − Δt/2 + (Δt/n)(j + ½) [@oncley_witte_isfs] [C10]. Cross-correlate raw sonic records with the processed product (Eq. 10). Read the sonic's filter delay from its manual and the processing settings from the configuration. Check the filter bandwidth against the measured spectrum: where does it fall to half power? *Example:* raw − product = 0.792–0.807 s; half power at 19.8–20.5 Hz, so the instrument filter is at 20 Hz (200 ms); catalog bandwidth parameter 5 Hz; τ = 0.60 s + (ε_IMU − ε_sonic). [C48–C51]
4. **Build the IMU time axis (Eq. 8).** Check that the rate is constant hour by hour and the residual scatter is a few ms. *Example:* scatter 1.6 ms. [C17]
5. **Compute the motion (Eq. 5–7, 9) and check it.** Integrate a test sine and confirm its amplitude is recovered. Check the attitude term against exact rotations (Eq. 4). Make sure the result is the same whatever the window edges: trim the first and last 100 s of the whole record. *Example:* without trimming, the last window's TKE change was +0.59 % instead of +0.05 %. [C20–C21]
6. **Correct (Eq. 4) and compute statistics (Eq. 11–15)** for each 30-min window, with the same rotation before and after.
7. **Sensitivity envelope (Eq. 22)** on the windy windows.
8. **Bound (Eq. 21)** for every window.
9. **Spectra and cospectra before and after (Eq. 16).** Look for spectral features at the IMU resonances (Eq. 19) and for the share of flux at high frequency.
10. **Coherence, gain and controls (Eq. 16–18).** Compare with a sonic at another height on the same structure; it should be at the chance level if the coupling is local. Use Eq. (18) before trusting any phase-based delay estimate.
11. **Decide.** If every |Δ| in steps 6–8 is below your accuracy requirement for the fluxes, the correction is not needed; the IMU still serves as a motion monitor.

## 5 Adapting the method

- **Different IMU.** If it outputs raw acceleration rather than gravity-free acceleration, remove gravity with an attitude estimate first. If it outputs orientation, motion slower than *f_c* can also be estimated; with gyro integration alone it cannot (Eq. 6–7).
- **Different sonic or logger.** Find the filter delay in the manual and any processing time shift in the configuration (Eq. 10). The output rate and the filter bandwidth are separate settings. The delay depends on the bandwidth.
- **Geographic instead of instrument coordinates.** Rotate the motion into the same frame as the wind, and pair components physically. Pairing sonic u with IMU y is valid only in one particular frame.
- **Structural estimates.** You do not need them for the correction, because the IMU measures the total motion. If you want to identify peaks, note that a clamp on a moving tower and cables tied to the boom both make a bare-tube, fixed-clamp estimate unreliable. A tap test on the boom with the IMU logging gives the frequencies directly.
- **Pitfalls found in this work.** A spline extrapolating past the window edge gave 55 % spurious effects; edge effects from the integration taper; overstated coherence significance from using K instead of n_d (Eq. 17); time stamps in processed products that differ from arrival times.

## 6 Worked example: results (17 Dec 2026, 48 half-hour windows)

**Motion.** IMU resonances: 0.425 Hz (x), 2.593 Hz (y), 4.380 Hz (z), plus a secondary y peak at 7.53 Hz. The y and z peak frequencies decrease with wind speed (r = −0.58, −0.71). With all three instruments (3.79 kg), Eq. (24) gives a first bending mode of 5.3–6.2 Hz, depending on the unknown mass centre of the sonic and mount; it is the same vertically and horizontally. Eq. (25) gives a torsion mode of at most 51 Hz. The two side-mounted instruments nearly balance about the boom axis (net 0.009 kg m). Measured: 4.38 Hz vertically and 2.59 Hz horizontally. Both are below the bending estimate, which ignores rotary inertia, the sonic cable and joint compliance (all lower f₁). The ideal tube predicts equal vertical and horizontal frequencies, but they differ by a factor of 1.7. The estimates assume a fixed clamp and a bare tube, so tower motion and the cable bundle are not included. Which structure each measured peak belongs to is not determined. {s6b_boom.json} [C31, C52]

For U ≥ 10 m/s (9 windows) the platform velocity was 20.5–56.7, 15.6–37.9 and 9.8–22.2 mm/s RMS (u, v, w; 0.2–10 Hz), a share of 0.28–0.55, 0.20–0.38 and 0.06–0.10 % (Eq. 20). Calm-window values of 0.7–1.6 mm/s are the IMU noise floor. The attitude term (8–30 mm/s in u, 0.1–30 Hz) is comparable to the translation (21–55 mm/s). Motion RMS scales as U^1.73 [1.48, 1.98], U^1.79 [1.54, 2.03] and U^1.19 [1.00, 1.37] (Eq. 26). {s4_band_rms.csv; s4_spectra.json; s6_controls.json; windows.csv} [C29–C34]

**Effect (Table 1).**

| Quantity | Best estimate, U ≥ 6 (n = 16): median / max | Max over sensitivity variants (Eq. 22) | Bound, any delay/sign/alignment (Eq. 21): median / max |
|---|---|---|---|
| u\* | 0.07 % / 0.22 % | 0.75 % | 1.8 % / 8.4 % |
| TKE | 0.019 % / 0.13 % | 0.22 % | 0.23 % / 0.62 % |
| ⟨w′T_c′⟩ (typical \|value\| 0.061 K m/s) | — / 1.7×10⁻⁴ K m/s | 2.6×10⁻⁴ K m/s | 5×10⁻⁴ / 1.5×10⁻³ K m/s |

The largest single sensitivity for u\* is the delay (0.75 %), then *f_c* (0.64 %) and the attitude term (0.56 %). {windows.csv; s2_sensitivity.json; s3_bound.json} [C35–C37]

**Spectra.** For U ≥ 10, the corrected spectra differ from the measured ones by at most 1.7 % (streamwise), 2.9 % (cross-stream) and 1.4 % (vertical) in any band. Cospectral changes are below 0.25 % of the total flux in every band. The vertical-spectrum slope is −1.62 before and after. 4.2 % of u′w′ lies above 0.5 Hz.

At 4.38 Hz the measured 32 m vertical spectrum has a narrow deficit (P = 0.896, Eq. 19), which the correction reduces to P = 0.980. At 12 m and 7 m, P = 0.992 and 1.015. {s4_spectra.json; s5_delay_scan.json} [C38–C41]

**Coherence and gain.** In 1–6 Hz the coherence with the motion is 0.107 at 32 m, 0.0075 at 12 m and 0.0046 at 7 m (chance level 0.0045). The gain (Eq. 18) at the most coherent bins is 6–16 (median by component), not 1, so the coherence is mostly wind forcing. Phase-based delay estimates were therefore ambiguous (0.70–1.05 s). The time-stamp chain (Eq. 10) gave 0.60 s; the analysis used 0.626 s, 26 ms away and inside the sensitivity range. {s6_controls.json; s8_timing.json} [C28, C42–C43, C48–C51]

**Not established.**
- The 0.60 s delay leaves out the latency difference of the two serial paths, of order 10 ms.
- Alignment was propagated ±5°, not estimated.
- Tilt slower than 0.1 Hz and gravity-removal error: the regression test is inconclusive.
- IMU amplitude scale: the chip's accelerometer calibration status was 0 all day.
- Flexure between IMU and transducers.
- Conditions above 13.8 m/s.
- Flow distortion by the tower and by the EC150 mounted beside the sonic.
- Only one day and one tower.

[C11–C13, C16, C44, C46]

## 7 Conclusions

The method needs an IMU on the sonic mount, the mounting rotation, the lever arm and a traced time-stamp chain. It gives the motion, the corrected wind, a sensitivity envelope and a delay-independent bound. In the worked example the correction changed u\*, TKE and ⟨w′T_c′⟩ by less than 0.75 %, 0.22 % and 2.6×10⁻⁴ K m/s under every variation tested, so it was not needed; the IMU remains useful as a motion monitor.

Tracing the time stamps also showed that the processed sonic time stamps were 0.60 s earlier than the measurements. This happens when the processing filter-bandwidth setting (5 Hz) and the instrument's actual bandwidth (20 Hz) differ; it matters when combining these sonics with other sensors, not for the sonic's own fluxes.

## References

See `references/references.yaml`; entries marked `verified: partial` carry caveats there.
@edson1998 · @miller2008 · @brooks2008 · @landwehr2015 · @prytherch2015 · @kilcher2017 · @gao2024 · @wilczak2001 · @kaimal1994 · @foken1996 · @schotanus1983 · @welch1967 · @carter1973 · @knapp1976 · @oncley_witte_isfs · @nidas_timetags · @nidas_csi_irga_sonic · @nidas_issue51 · @campbell_irgason · @bosch_bno055 · @blevins1979 · @irvine2010

## Figures
1 `results/figures/fig1_spectra` · 2 `fig2_cospectra` · 3 `fig3_effect_vs_wind` · 4 `fig4_sensitivity` · 5 `fig5_coherence_by_height` · 6 `fig6_delay_scan`

## Appendix A — Constants used in the worked example

| Symbol | Value | Source |
|---|---|---|
| **S** | diag(−1, −1, +1) | mounting (operator) |
| **r**ᵢ | (0.4953, 0, −0.0191) m | mounting (operator) |
| *f_c* | 0.1 Hz | this work |
| window / padding / edge trim | 30 min / 120 s / 100 s | this work |
| Welch segment | 4096 (spectra), 16 384 (cospectra) | this work |
| τ | 0.60 s (chain); 0.626 s used | Eq. (10), results/s8_timing.json |
| masses on the mount | sonic + mount 1.25 kg (a unknown, 0–0.53 m); EC150 2.0 kg (a = 8 in, y = 2 in); quad disk 0.544 kg (a = 16 in, y = −8 in) | operator |
| E, G, ρ (6061-T6 aluminium) | 68.9 GPa, 26 GPa, 2700 kg/m³ | typical handbook values (not independently verified here) |
| code | analysis/ac001lib.py (Eq. 4–9, 11–13, 17), s3_bound.py (Eq. 21), s2_sensitivity.py (Eq. 22), s6_controls.py (Eq. 18), s6b_boom.py (Eq. 23–25), s8*.py (Eq. 10) | |
