# OCR1 FROZEN CRITERIA: the Milky Way curve past 27.5 kpc from Gaia DR4 Cepheids, RR Lyrae and DESI halo stars

2026-12-02 (Gaia DR4 release day). Test lane, commissioned by the owner's request for new DR4 combinations. Written and
committed alone, before any script of this lane exists and before any Gaia DR4 row of any table was read by this lane.
Adopts nothing. kappa = 1/2 and 5.41 are FITTED. Footings never pooled. Rule 6 stays ADOPTED.

## 0. What I had seen before freezing

- DR4 data model pages (read through a fetch agent; no data rows): `vari_cepheid` (19,339 rows) and `vari_rrlyrae`
  (246,380 rows) have **no distance or distance-modulus column**; they carry `type_best_classification`,
  `mode_best_classification`, `best_classification`, `pf`, `p1_o`, `int_average_g/bp/rp`, `g_absorption`,
  `metallicity`, `average_rv`, `average_rv_error`. DR4 source ids are not DR3 ids; `dr3_neighbourhood` (source_id,
  dr3_source_id, angular_distance, magnitude_difference, probable_match) is the crossmatch. The brief's "4,154
  Cepheids with DR4 distances" is not found in the data model; this lane computes every distance itself (section 2).
- One ESA TAP metadata query was refused with HTTP 429 (queue full). No DR4 row has been read.
- The registered rows (DR4TL1 `TASKS.md` rows MW1-MW10, MW21, MW22, MW24), MWB1 `mwb1_score.py`, LFL1 `lfl1_score.py`,
  DR4HIS1 `mw_HISTORY.md` lines 41, 147, 170 (decision 11-25 line 16: P5 gets no self-built analysis).
- DR3-era halo results already in the record: RAW1 (DESI DR1 BHB, DR3 proper motions; beta 0.671 / 0.685 / 0.441, 55-80
  not measurable), RRL3R (PS1 RR Lyrae broken profile a_in 5.291, a_out 3.934, rb 39.03 kpc, its covariance in
  `rrl3r_results.json`; score-cut variants a_out 4.20 / 3.36; single 4.769), DR4HIS1's measured slopes (-0.306, -0.309)
  from the release-day self-built curve as printed in a commit message. No DR4 OCR1 number exists.

## 1. Status of the words (fixed before data)

Decision 11-25 line 16 gives the P5 rows (30-60 kpc) no self-built analysis, and SB1 is the registered self-built
analysis for P2. **Every OCR1 label is INFORMATION: it fills no registered row, changes no sealed label and carries no
verdict weight unless the owner decides otherwise.** Labels are produced by the registered scorers, run unchanged, on
OCR1's measurement files (section 6). This lane never reads the release-day session's gamma-hat or fit lines and never
runs its wrapper, G-steps or catalog_builder.

## 2. Distances (this lane's own; fixed)

Frame for everything: R0 = 8.122 kpc, z_sun = 20.8 pc, v_sun = (12.9, 245.6, 7.78) km/s (RAW1 nominal; MWB1's model
frame). MWB1 / LFL1 apply their own R0 robustness set.

**Classical Cepheids.** `type_best_classification = 'DCEP'`, `mode_best_classification` in ('FUNDAMENTAL',
'FIRST_OVERTONE'). First-overtone periods fundamentalised: P_F = P_1O / (0.716 - 0.027 log10 P_1O). Keep
1 <= P_F <= 60 d. Wesenheit W = int_average_g - 1.90 (int_average_bp - int_average_rp). Absolute Wesenheit (Ripepi et al.
2022, PWZ in Gaia bands): W_abs = -5.988 - 3.176 (log10 P_F - 1) - 0.520 [Fe/H]. [Fe/H] from the disc gradient
[Fe/H] = 0.57 - 0.060 R (R in kpc, Genovali et al. 2014), iterated 4 times with R from the current distance. Per-star
distance-modulus error 0.12 mag (6 %). Distance-scale systematic: norm_frac 0.03 in the measurement file.
Brackets (section 7): no metallicity term ([Fe/H] = 0); the table's own `metallicity` where metallicity_error < 0.3.

**RR Lyrae.** `best_classification` RRab (case-insensitive match). M_G = 0.32 [Fe/H] + 1.11 (Muraveva et al. 2018),
[Fe/H] = -1.5 for every star (halo). G0 = int_average_g - g_absorption; stars with null g_absorption use
A_G = 0 if |b| > 30 deg, else are dropped. Per-star error 0.15 mag (7 %). Bracket: M_G +- 0.10 mag (scale).

**Distance-scale gate D1 (both tracers, before any velocity is fitted).** Stars with parallax / parallax_error > 10 and
ruwe < 1.4: median of parallax x d_phot (mas x kpc) must lie in [0.93, 1.07] (raw parallax, no zero-point correction;
also printed with +0.02 mas). Fewer than 20 such stars: gate reads NOT EVALUABLE and is reported. Gate fails:
**NO VERDICT (DISTANCE SCALE)** for that tracer.

## 3. Samples

**Cepheid disc (DC).** Section 2 Cepheid cuts; ruwe < 1.4; finite pmra, pmdec and errors; heliocentric d < 30 kpc;
outside circles LMC (80.89, -69.76) radius 12 deg and SMC (13.19, -72.83) radius 7 deg; |z| < 3 kpc; 4 <= R < 35 kpc.
Line-of-sight velocity: `average_rv` only, used where finite and average_rv_error < 5 km/s; otherwise the star enters with
its proper motion only.

**Halo BHB (HB, primary halo route).** RAW1's nominal sample (RAW1 `load`/`build` run read-only from `raw1.py`; Sgr band
15 deg, |v_gsr| <= 400, 20 <= r < 80 kpc), DESI DR1 MWS_BHB v1.0 (sha256 5669c821...5246). DR4 proper motions replace
the file's DR3 ones: DR3 source id -> `dr3_neighbourhood` rows with probable_match true; a star keeps a DR4 proper
motion only if exactly one probable match exists, else it has none. RAW1's PM quality rule with DR4 ruwe < 1.4.

**Halo RR Lyrae (HR, second halo route).** Section 2 RRab; ruwe < 1.4; |b| > 20 deg; |B_Sgr| >= 15 deg (RAW1's Sgr frame);
outside LMC 15 deg, SMC 8 deg, and 3 deg circles at Fornax (40.00, -34.45), Sculptor (15.04, -33.71), Draco (260.06,
57.92), Ursa Minor (227.29, 67.22), Sextans (153.26, -1.61), Carina (100.40, -50.97), Leo I (152.12, 12.31), Leo II
(168.37, 22.15), Bootes I (210.03, 14.50); 20 <= r < 80 kpc; tangential speed (Galactocentric-rest, reflex removed)
<= 800 km/s. Query side: int_average_g >= 16.0 (r >~ 15 kpc), so nearer stars are never fetched.

## 4. Disc curve from Cepheids (DC)

Bins in Galactocentric cylindrical R (kpc): 1 kpc wide from 4 to 15, then 15-16.5, 16.5-18, 18-19.5, 19.5-21, 21-22.5,
22.5-25, 25-27.5, 27.5-35. A bin with fewer than 8 stars is merged into its inner neighbour (repeat); point R = median R.
Per bin, maximum likelihood over (V, mean v_R, mean v_z, s): each star's Galactocentric velocity is drawn from
N((v_R, V, v_z) in its own cylindrical frame, s^2 I), observed through its proper motion (2 components, errors with the
pmra-pmdec correlation, plus the 6 % distance error propagated as in RAW1's `pm_arrays`) and, where present, its
average_rv. One pass of 4-sigma clipping (Mahalanobis residual of a star against its bin's fit), then refit.
sigma_stat per bin = the half width of the 68 % interval of 200 bootstrap resamples of the bin's stars (seed 61202).
No asymmetric-drift correction (young tracers; s is reported; a correction s^2 / V is printed for information).

## 5. Halo curve (HB primary, HR second)

**Model.** V_c(r) = V40 (r / 40 kpc)^s, two parameters, for all r (extrapolated beyond 80 kpc).
**Tracer density** n(r): RRL3R's PS1 RRab broken law (a_in 5.291, a_out 3.934, rb 39.03 kpc, its full covariance).
**Anisotropy** beta(r): piecewise constant on RAW1's bins 20-30, 30-40, 40-55, 55-80; held at the 20-30 value inside 20 kpc
and at the outermost usable value beyond. Measured on HB with DR4 proper motions by RAW1's `fit_beta` (unchanged; its
usable rule: median tangential PM error below the bin's line-of-sight dispersion and >= 30 stars). If 55-80 is not
usable, it holds the 40-55 value and its error is the bracket 0.2-0.8 (RAW1 / RRL3R rule).
**Jeans.** sigma_r^2(r) = [1 / (n I)] Integral_r^inf n I g ds, I(s) = exp Integral 2 beta / s', g = V_c^2 / s; exact for
piecewise power laws (segment boundaries at 20, 30, 40, 55, 80 and rb).
**HB likelihood:** v_gsr,i ~ N(mu, sigma_r^2(r_i) (1 - beta(r_i) sin^2 eta_i) + e_i^2), mu free.
**HR likelihood:** each star's 2-D Galactocentric-rest tangential velocity (DR4 PM x d_phot plus the solar reflex)
~ N(m_i, projected [sigma_r^2 ((1 - beta) I + beta r^ r^T)] + PM errors + (0.07 v_t)^2 distance term), m_i the
projection of a mean azimuthal rotation v_phi (free, RAW1's convention). beta from HB (DR4).
**Derived points:** V at 30, 40, 50, 60 kpc and the 30-60 mean (mean of the four). **Errors:** 300 draws, each a
bootstrap of the stars plus a draw of (a_in, a_out, rb) from RRL3R's covariance plus each measured beta drawn from its
own error (seed 61203); sigma = half the 16-84 % width. These errors are written as sigma_stat (norm_frac 0) with the
note that the four points share two parameters (the scorer's vector chi^2 treats them as independent: the vector label
of a halo file is printed and NOT used as a word).

## 6. Scoring (registered scorers, run unchanged)

Three measurement files in MWB1's schema: `ocr1_dc_<release>.json` (Cepheid curve), `ocr1_hb_<release>.json` (BHB
points at 30, 40, 50, 60), `ocr1_hr_<release>.json` (RR Lyrae points). Run, capturing stdout:
`python3 -B closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py --score <files>` and
`python3 -B closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py --score <files>`.
Rows read: P2_V20, P2_slope_15_22, P2_slope_15_27.5, P2_Vc_R0 (DC; with CFG532's estimator inside MWB1), P5_V30 to P5_V60
(HB, HR; and DC wherever its curve reaches), P5_mean_30_60 as a scalar from section 5 (HB, HR) passed in `scalars`.
Form B's numbers are the sealed CFG553 bands both scorers carry (every radius 30-60 has one: no new form B number is
needed). LCDM's own prediction = LFL1's predicted halo (four masses, Dutton-Maccio c, Cautun+20 contraction); MWB1's
fitted NFW is printed beside it as the sealed rule's rival. Labels: MWB1's (FRAMEWORK-SUPPORTED / FRAMEWORK-EXCLUDED /
BOTH EXCLUDED / NOT DIAGNOSTIC) and LFL1's (FORM B PREFERRED / PREDICTED HALO PREFERRED / LEVEL / BOTH EXCLUDED), each
per footing, canonical and alt, never pooled. The P5 rows: the external-field dipole is a limit, stated, not added
(sky-averaged tracers).
**Escape speed (MW24):** not measured here; form B's numbers are printed as information only.

## 7. Brackets and FRAGILE

A label is **FRAGILE** if any bracket changes it. DC: no metallicity term; Gaia metallicity column; PW zero point +-0.05
mag. HB: density single law 4.769; a_out 4.20 and 3.36 (RRL3R's score-cut variants); BHB own slope 5.289 (RAW1);
beta 55-80 at 0.2 and 0.8 (if measured, its value +- 2 sigma); velocity errors x 1.3086 (RRL3R's X). HR: the same
density brackets; M_G +- 0.10 mag. The DR3 rehearsal is never a bracket.

## 8. Known answers and twins (gate; run before DR3 and DR4)

- KA-J: the Jeans integral matches a closed form (single power-law n, constant beta, power-law V_c) to 1e-6.
- TW-DC: 20 mock Cepheid discs (seed 61210 + k): 2,500 stars, R in 4-27.5 kpc (exponential scale 3.5 kpc plus a flat
  10 % tail), azimuth within +-60 deg of the Sun, true V = 230 (R / 8.122)^-0.12, s = 12 km/s, PM errors 0.02 mas/yr,
  6 % distance errors, average_rv for 40 % with 2 km/s. Gate: per-bin pull mean |<= 0.5|, pull sd in [0.6, 1.5]; the
  15-27.5 slope inside 2 sigma of the truth in >= 17 of 20.
- TW-H: 20 mock halos (seed 61220 + k): 1,500 BHB-like stars (los errors 8 km/s, positions drawn from n(r) on random
  sky outside |B_Sgr| < 15) and 6,000 RR-Lyrae-like stars (PM errors 0.05 mas/yr x 10^(0.2 (G - 19)), 7 % distances),
  true V_c = 185 (r / 40)^-0.08, beta (0.67, 0.69, 0.44, 0.44), velocities drawn from the exact Jeans sigma_r. Gate per
  route: pull mean |<= 0.5| and pull sd in [0.6, 1.5] for V30, V40, V50, V60.
- MU-H: the same with true V_c 10 % higher: the mean recovered V40 must be >= 7 % above TW-H's.
- MU-DC: the truth slope -0.25: the mean recovered 15-27.5 slope must be < -0.20.
A failed gate: **NO VERDICT (KNOWN ANSWER)** for that route, reported first, and checked as hard as a pass.

## 9. Order, data access and code

1. This file, committed alone. 2. Script + twins (section 8). 3. DR3 rehearsal (NON-SCORING, labelled so on every line):
DR3 Cepheids / RR Lyrae and DR3 astrometry from CDS VizieR (I/358/vcep, I/358/vrrlyr, I/355/gaiadr3), BHB with the
file's own DR3 PMs; same code, same scorers. 4. DR4: ESA TAP, async, one query at a time, narrow columns; on HTTP 429 wait
>= 10 minutes; the release chain has priority. DR4 column names are read from TAP_SCHEMA first; a renamed column is
mapped and recorded in DEPARTURES.md with no other change. Raw query outputs are kept outside the repository with their
sha256 recorded. Any change after a DR4 number exists goes to DEPARTURES.md with the as-frozen reading printed first.

## 10. What OCR1 is not

Not a registered row, not SB1, not a published analysis. A FRAMEWORK-SUPPORTED word here is not a pass of the theory; a
FRAMEWORK-EXCLUDED word is not a kill. Both are verified with equal effort (the bracket set, the twins, the DR3
rehearsal). Never "cold dark matter" for the framework's fluid.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
