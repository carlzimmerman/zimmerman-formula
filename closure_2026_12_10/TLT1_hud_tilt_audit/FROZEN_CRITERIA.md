# TLT1 frozen criteria (2026-12-10): is disc inclination the last systematic in G10c?

TEST lane, Carl's decision (2026-12-10): keep working on the open gates. Information only: adopts nothing, changes no
gate word (10/5/2). kappa = 1/2 and 5.41 FITTED. Footings canonical / alt, never pooled. Law nu(y) = 1/2 + sqrt(1/4 +
1/y). Cold dark energy is a gravitating field component, never a particle. Committed alone, before any TLT1 code or
number. Any later change is a numbered entry in `DEPARTURES.md`.

Not blind. Known to the author before this freeze: RHC1 (FM v1 on 9 Gault+2021 cubes: median Delta -0.788 / -0.827;
fitted i 24-85 deg; i needed for -0.10 = 6-28 deg; law-mock bias -0.11 on 13 passing Gault-template mocks; K2 FAIL
0.059); FMX1 D1(a) (RHC1's mock generator planted an untruncated gas disc, so its mocks' true Delta was below 0); FMX1
v5a's K2 log (DDO 87 fitted i 33 vs SPARC 46, signed +0.104, 0.015 at SPARC's i; DDO 168 0.214, 0.199 at SPARC's i);
ORI1 (orientation-free: -0.20 if aligned, -0.66 independent, ~-0.41 for a 50 % mixture); RAW10's optical q; Gault+2021
Table 3 (morphological i at q0 0.1 / 0.4, MP kinematic i); MLS1 / DeepSeek AGC 748816 (-0.119 at 29 deg vs -0.649 at
63 deg, 80 % of the offset). No TLT1 inclination, Delta or mock number was computed before this file. One timing probe
(one mock, one fit, wall seconds and memory only; no tilt or Delta printed) sized the mock budget.

## 0. Data (on disk only; no network)

- The 11 Gault+2021 reduced VLA cubes in RHC1's git-ignored `raw/gault2021/DataCubes/` (sha256 in RHC1's
  MANIFEST.sha256), read with `python3 -I`.
- The record's AGC 114905 C+D cube: RHC1's K0 cube `deepseek_push/AGENTS_2026_12_10/CUBE_CD/work/agc114905_CD12.cube.fits`
  (for K0), and `RAW_CUBE/work/agc114905_CD.cube.fits` as information (one more cube of the same galaxy).
- RHC1's stored v1 fits (`rhc1_huds.json`, `rhc1_k0.json`, `rhc1_k2.json`), RHC1's `fm.py`, `mock.py`, `rhc1_run.py`
  (imported, never edited). FMX1's committed mock set-ups (`fmx1_setups.json` at 5b0f361472: D, M*, R_d, M_HI, R_HI,
  rms, v_sys per cube) and FMX1's committed truncated-disc mock truth (`mock5.py` at 5b0f361472), copied verbatim into
  `tlt1_mock.py` with only the import changed to RHC1's `fm`.
- RAW10's `raw10_table.csv` (optical DR10 q, sq) and `raw10.out` (AGC 114905 optical q 0.847 +- 0.148).
- Gault+2021 Table 3 (`closure_2026_12_07/HRC1_hud_resolved_curves/raw/2101.01753/VLAHUDs.tex`): i at q0 0.1, i at
  q0 0.4, i_MP (MP2019/2020 kinematic), parsed by the run script.

The galaxy set for every median is RHC1's 9 quality-passing Gault rows (AGC 114905 Gault cube, 122966, 219533, 229110,
238764, 248937, 248945, 334315, 749290). AGC 748738 and 749251 (RHC1 quality FAIL) get their inclinations measured and
reported, never in a median. AGC 114905 C+D is information.

## 1. Four inclination methods, each blind to the law

Delta never enters any method. Every method returns i and a 1-sigma error per galaxy.

**(a) HI moment-0 morphology (outer isophote ellipse).** Moment 0 from RHC1's 3-sigma mask (`fm.make_mask`,
`fm.moments`). Isophote levels f = 0.15, 0.25, 0.35 of the moment-0 peak (peak after smoothing by one beam sigma). At
each level the connected region above it containing the flux centre is taken; its uniform-weight second moments give
the observed semi-axes A = 2 sqrt(lambda_1), B = 2 sqrt(lambda_2). Beam deconvolution as for a Gaussian isophote:
A_d^2 = A^2 - 2 ln(1/f) sigma_b^2 (same for B; sigma_b = geometric-mean beam sigma; floor 0.05 A_d^2). q_obs = median
over the three levels of B_d / A_d; its error = half the range over levels, floor 0.03. Mock calibration (section 3)
maps q_obs to q_cal (the thin-disc cos i the mocks would read). Thickness: i = arccos sqrt((q_cal^2 - q0^2) /
(1 - q0^2)), q0 = 0.3 central, 0.2 and 0.4 bracketing; the quoted error adds in quadrature the q error propagated, the
mock scatter and half the q0 bracket.

**(b) Kinematic tilted-ring fit alone.** RHC1's FM v1 (`fm.fit_cube`, half-beam nodes, NNLS rings) with the
inclination prior switched off (prior sd 1000 deg), started at i = 20, 45 and 70 deg; the start with the lowest cost is
kept; bounds 10-85 deg as v1. Mock-calibrated (section 3).

**(c) Optical axis ratio** (as RAW10): DR10 q with q0 = 0.3, bracket 0.2 / 0.4; error from sq (and half the bracket).
AGC 114905: RAW10's q 0.847 +- 0.148. AGC 122966 has no DR10 q on disk: (c) has n 8. No mock control (external).

**(d) Gault+2021 published.** Central = their morphological i at q0 0.1; error = their quoted error; their q0 0.4 value
and the MP kinematic i are shown beside. No mock control here (external).

## 2. Delta under a method; the law-required inclination

- For every galaxy and method: Delta_m = Delta_v1 + 2 log10(sin i_v1 / sin i_m), with Delta_v1 and i_v1 RHC1's frozen
  v1 values (V scales as 1/sin i; g_N unchanged). This is RHC1's i_10 relation.
- i_req per galaxy and footing: the i at which Delta = -0.10 (RHC1's i_10, recomputed).
- Per galaxy: whether any method lies within its own 1 sigma of i_req (counts reported).
- Morphological plausibility of i_req: PLAUSIBLE if i_req lies inside method (a)'s 2-sigma interval taken over the
  whole q0 bracket 0.2-0.4 (a round outer HI disc allows a low tilt); FORBIDDEN otherwise. Counts reported.
- Median Delta over the 9 rows per method and footing; shift against RHC1's -0.788 / -0.827.
- LCDM like for like: RHC1's `lcdm()` (LAW2's LCU1, R1-R4 x NFW / DC14) on the same 9 rows with g_obs rescaled by
  (sin i_v1 / sin i_m)^2, for each method.

## 3. Mock calibration of the low-inclination bias (ORI1's lesson: an average over many mocks, never one plant)

- Generator: `tlt1_mock.py` = FMX1's committed `mock5.make_mock` (RHC1's cloud generator, truncated-disc truth),
  law-obeying (dlt = 0). Per galaxy the set-up is that cube's own (template cube: beam, pixel, channels, rms, v_sys;
  D, M*, R_d, M_HI, R_HI from `fmx1_setups.json`; R_g = R_HI / 3, truncation at R_HI). sigma 8 km/s; z0 uniform
  0.1-0.5 kpc; PA uniform 0-360.
- **Calibration set:** per galaxy 35 mocks, i_true in {10, 20, 30, 40, 50, 60, 70} x 5 seeds (seed = 20261210 +
  1000 * galaxy index + mock index). All 11 Gault cubes get calibrated (AGC 114905 C+D information: not calibrated).
- Method (b): the mean recovered i at each i_true, forced non-decreasing (running maximum), is inverted by linear
  interpolation: i_corr = the i_true whose mean recovered i equals the observed i_b. Observed values below the curve's
  first point map to 10 deg; above its last point, to 70 deg (flagged). Error: the mock sd at the bracketing i_true
  (interpolated), in quadrature with the fit error.
- Method (a): the same inversion on q (mean q_obs against cos i_true, forced non-increasing in i_true).
- **The averaged bias** per galaxy and method = mean(recovered - true) over the mocks at i_true <= 30 deg, reported.

## 4. Controls

- **K0 (reproduce RHC1):** recomputing Delta_m with i_m = i_v1 must give RHC1's medians -0.788 / -0.827 within
  0.005, and the per-galaxy i_req must match RHC1's i_10 within 0.2 deg. Fail -> stop, word NOT EVALUABLE.
- **K1 (planted law-obeying mocks at low tilt, recovered after correction):** 36 fresh mocks: the 9 median galaxies'
  set-ups x i_true in {12, 15, 22, 28} (seeds 20269999 + index). Each mock: FM v1 with RHC1's morphological
  prior (Delta_v1, i_v1, as RHC1 ran it), then methods (a) and (b) with their per-galaxy calibrations, then Delta_m by
  section 2. Oracle = Delta_v1 rescaled to the true i. Per method: PASS if |mean(Delta_m - oracle)| <= 0.05 dex AND
  |mean(i_m - i_true)| <= 5 deg AND |mean Delta_m| <= 0.10 (canonical footing; alt shown). Mocks whose v1 fit returns
  NaN are counted as failures of that method (no silent drop; the count is reported).
- **K2 (RHC1's failing SPARC control; is tilt handling what fails it?):** RHC1's K2 set-up (`rhc1_run.prep_lt`, the
  three LITTLE THINGS cubes at R_last / 4 beams). (i) v1 with i free (RHC1's prior) must reproduce RHC1's 0.059 within
  0.005; (ii) v1 with i and PA held at Iorio+2017's means (from RHC1's `raw/iorio/finalrot.zip`; SPARC's i if Iorio's
  are not readable). Reading: if (ii) passes RHC1's line (median |log V ratio| <= 0.05, each <= 0.10) the tilt handling
  is what fails K2; if (ii) still fails, tilt is not (or not alone) what fails it. (iii) Methods (a) and (b) are run on
  the three prepared cubes and their raw tilt errors against Iorio's i are reported (information; no calibration).
- **MUTATE:** (M1) a0 x 10: every method's median must move by >= 0.2 dex (the pipeline sees the law). (M2) 12
  law-VIOLATING mocks (dlt = -0.60, i.e. V_c^2 planted 0.6 dex below the law; the 9 set-ups at 20 deg plus 3 of them at
  12 deg; seeds 20268888 + index), run as K1: method (b) and (a) corrected must read mean Delta_m <= -0.40, i.e. a low
  tilt correction must not manufacture the law out of a real deficit. If M2 fails for a method, that method cannot
  carry TILT EXPLAINS.

## 5. Words (per footing, never pooled)

A method is **qualified** when: (a) or (b) passes K1 and M2 (for (b) also agreeing with morphology, below); (c) and (d)
have no mock control here and are qualified only for PART, and only if they agree with morphology.
Agreement with morphology: |i_m - i_a| <= sqrt(sigma_m^2 + sigma_a^2) on at least 6 of the 9 rows.

- **TILT EXPLAINS G10c:** the median Delta_m >= -0.10 under a qualified mock-controlled method ((a) or (b)).
- **TILT EXPLAINS PART (dex shift stated):** not the above, and some qualified method lifts the median by >= +0.10 dex
  over RHC1's v1 median.
- **TILT DOES NOT:** every qualified method lifts the median by < +0.10 dex (or lowers it).
- **NOT EVALUABLE:** K0 fails, or no method is qualified.

Also reported, information: per galaxy the spread across methods (max - min of central values; chi^2 of agreement with
the weighted mean); the share of the deficit removed going from the optical tilt (c) to each HI tilt ((a), (b)),
= [Delta_HI - Delta_opt] / (0 - Delta_opt), with "DeepSeek's AGC 748816 pattern reproduced" when that share >= 0.5 and
the HI tilt is lower than the optical; and AGC 748816 itself (no cube: the MLS1 / RAW10 arithmetic is recomputed and
checked against -0.119 / -0.156 and -0.649 / -0.687).

## 6. By-hand guess (before any number)

(a) morphology will read 30-55 deg like Gault's 26-54 (it uses the same maps), so medians near RHC1's: about -0.75.
(b) kinematic-only will scatter widely (15-85 deg) and the mocks will show it overestimates i below 30 deg by ~10 deg;
after correction some galaxies drop toward 20 deg, lifting (b)'s median by 0.1-0.2 dex at most. (c) optical 27-58 deg:
about -0.7. (d) Gault: about -0.7 (238764 moves most, from v1's 85 to 48). i_req 6-28 deg is FORBIDDEN by the
morphology for most galaxies. Guess: **TILT DOES NOT** on both footings, possibly PART via (b) if its correction is
large. AGC 748816's pattern (HI tilt far below optical) reproduced in at most 2 of 9 galaxies.

## 7. Machine rules

Peak RSS under 4 GB (two worker processes for the mocks; each checks); disk watchdog pauses below 15 GB free and
resumes above 20 GB (no swap condition); results checkpointed per mock (jsonl) and resumable; SIGTERM checkpoints and
exits. No git gc. No home paths, usernames or emails in any committed file. Lean certificate of the tally
(`TLT1.lean`).
