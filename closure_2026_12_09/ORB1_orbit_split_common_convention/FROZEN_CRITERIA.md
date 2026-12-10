# ORB1 FROZEN CRITERIA: does CLU1's rotation-versus-dispersion split survive one common mass convention?

Opened on Carl's words in chat 2026-12-09, "Yes, start it", answering whether to start a lane testing if CLU1's
rotation-versus-dispersion split survives fixed mass-to-light ratios. Committed alone, before any ORB1 script or ORB1
number. **Information only: adopts nothing, changes no gate word** (record 10 PASSES / 5 FAILS / 2 NOT DECIDED).
kappa = 1/2 and 5.41 are FITTED. Canonical a0 9.3603e-11 and alt a0 1.1312e-10 m s^-2: footings never pooled.
No web fetch (nothing outside committed files; if a family lacks a committed input, that cell is NOT EVALUABLE).
Light compute.

Read before this file (published numbers only, no ORB1 statistic computed): CLU1 RESULT.md and clu1_master.csv family
medians and log y ranges; the input files below (headers, columns); QX18 README; LCU1's SPARC-R5 recipe.

## 0. The clue and the sign

CLU1 clue 2 (origin 1c5986b0d5): at comparable y, rotation-supported low-surface-density families sit LOW against
form B (HUD -0.507 / -0.545, FRIDA -0.346 / -0.384, MCQ -0.238 / -0.273, TDG -0.629 / -0.666, AGC 114905 -0.996 /
-1.033) while gas-free dispersion/pressure-supported families sit HIGH (COMA +0.315 / +0.275, G10d +0.216 / +0.194).
Residual = log10(g_data / g_formB) at the row's radius; positive = data above form B.

## 1. Rows (built exactly as CLU1 builds them, by executing clu1.py's row builders read-only)

Rotation, low density ("R side"): HUD (RAW10), AGC 114905 (RAW_CUBE C+D central), FRIDA, MCQ, TDG (HLD1 rows).
Dispersion ("D side"): COMA (Freundlich+2022 table, HLD1 rows), G10d (QX18's 7 Humphrey+2006 ellipticals, QX18's
per-galaxy statistic: mean over 2, 4, 8 R_e). Reference rotators: SPARC-R5 (LCU1's last-three-point rows, 153).
Within-family: SPARC-G10a (QX8 grader, 175 galaxies, grader Upsilon and fixed Upsilon 0.5/0.7) and the HUD rows.

Each convention changes a row only through its stellar mass (every row) or the dispersion-side estimator; the data
side (V^2/R at the measured radius for rotators; the published sigma / hydrostatic mass for D) is never refit.
Residual under convention c = record residual + delta_c, delta_c computed by re-evaluating form B (and, for D rows,
the observed acceleration under the estimator) with the changed inputs at the row's own radius:
- point-mass rows (HUD, AGC, FRIDA, MCQ, TDG): g_bar scales with M_b' = M_b + (f - 1) M_*;
- SPARC-R5: g_bar recomputed from the rotmod files' V_gas, V_disk, V_bul at the same three points with Upsilon_d
  = 0.5 f, Upsilon_b = 0.7 f (LCU1's recipe);
- COMA: g_bar at the estimator radius from the stellar mass f M_* (gas-free);
- G10d: QX18's offsets() executed with ups = f x ups_krou, and the hydrostatic bias term below.

## 2. Conventions (frozen grid; applied identically to every family unless the row says otherwise)

Stellar-mass axis M:
- **M0 record** (each family's record stellar mass; K0).
- **M1 Salpeter everywhere**: every family's M_* x f_S, f_S = median(ups_salp / ups_krou) over the 7 Humphrey
  galaxies (the one committed same-source Kroupa/Salpeter pair), applied to all families alike.
- **M2 Chabrier everywhere**: M_* x 0.924 (Kroupa-to-Chabrier, Madau & Dickinson 2014 conversion factors 0.66 / 0.61;
  quoted from memory, no fetch: flagged).
- **M3 population synthesis everywhere (the common convention asked for)**:
  - optical rotators: the record's Bell+2003 g-r relation (log M/L_r = -0.306 + 1.097 (g-r) - 0.093; DTF1 / WRB1 /
    ARM2 constants) with L_r and g-r from RAW10's one DR10 chain (cog total fluxes, nanomaggies, extinction as AGE1)
    where committed (HUD, AGC 114905); FRIDA has no committed own colour: Bell at the record default g-r 0.35 and the
    record L_r (flagged);
  - MCQ: M_* = 0.5 L[3.6] from McQuinn+2022 Table 1's 3.6 um flux (SPARC's SPS convention; IRAC zero point
    280.9 Jy, M_sun[3.6] = 3.24);
  - SPARC-R5: Upsilon[3.6] 0.5 / 0.7 (already SPS; = M0);
  - TDG: no committed photometry: record M_* (Lelli+2015), NOT recomputable (flagged);
  - COMA: the published full-spectrum SSP M/L (already population synthesis; = M0); no committed colour;
  - G10d: Humphrey's SPS ups_krou (= M0).
- **M3S**: M3 then x f_S everywhere (population synthesis with a Salpeter IMF).
- **M4 adverse IMF mismatch bracket**: the D side's IMF base is not stated in committed files for Coma; M4 multiplies
  COMA and G10d stellar masses by f_S and leaves the R side at M0 (the direction that closes the split).
  M4 is the one convention not applied identically; it is a bracket on an unknown base, and is counted in "every
  convention" for SURVIVES but cannot alone make CONVENTION-DRIVEN.

Dispersion-estimator axis E (COMA only; rotators always V^2/R at the measured radius):
- **E0 Wolf+2010** (record): g_obs = 3 sigma^2 / r_1/2 at r_1/2 = (4/3) R_e, g_bar = G (M_*/2) / r_1/2^2.
- **E1 Walker+2009**: M(<R_e) = 2.5 sigma^2 R_e / G; g_bar from the Sersic (Prugniel-Simien) enclosed fraction at R_e.
- **E2 Errani+2018**: M(<1.8 R_e) = 3.5 (1.8 R_e) sigma^2 / G; g_bar likewise at 1.8 R_e.
- **E3 Jeans, constant anisotropy beta in {-0.5, 0, +0.5}**: Prugniel-Simien deprojection of the published Sersic
  n, R_e; spherical Jeans in form B's field g = nu(g_N/a0) g_N (spherical: the action's field equals the law, as
  QX18); predicted luminosity-weighted sigma_los inside R_e; residual = 2 log10(sigma_obs / sigma_pred).
Hydrostatic axis b (G10d only): b in {0, 0.1, 0.2} (the record's bracket, HSB1/RB1/QX30); M_true = M_HSE / (1 - b),
residual + log10(1/(1-b)). Hot gas is neglected as in QX18 (no committed profiles): noted, not bracketed.

Grid per footing: 6 M x 6 E (Wolf, Walker, Errani, J-0.5, J0, J+0.5) x 3 b.

## 3. Split statistics (one point per family; matched y)

y windows are recomputed under each convention. A family enters a window statistic only with >= 3 rows in it.
- **S1 (primary, the clue at matched y)**: median(COMA) minus the equal-weight mean, over R-side families with >= 3
  rows inside COMA's log y range widened by 0.25 dex each side, of each family's median inside that window.
- **S2**: median(G10d) minus the median of SPARC-R5 rows inside G10d's log y range +- 0.25 (dispersion vs ordinary
  rotators at high y; no R-side family reaches it).
- **S3**: median(COMA) minus the median of SPARC-R5 rows in COMA's window (dispersion vs ordinary rotators at low y).
- **S_fam** (CLU1-style, unmatched): mean(COMA, G10d medians) minus mean(HUD, FRIDA, MCQ, TDG medians).
Errors: bootstrap (2000, seed 20261209) resampling objects within each family, every family independently, window
membership recomputed per draw; sigma = bootstrap SD; 95 % CI = percentiles. S/sigma reported.

## 4. Words (per footing; Carl's word needs both footings to agree, otherwise "split by footing")

On S1 over the full grid:
- **SURVIVES**: S1 / sigma > 2 in every grid cell.
- **CONVENTION-DRIVEN**: in at least one cell of an identically applied convention (M0-M3S with any E), S1 / sigma
  < 2 AND S1 <= 0.25 dex (the split closes to under a third of CLU1's ~0.8).
- **UNDECIDED**: anything else (some cell below 2 sigma without closing, or a needed family NOT EVALUABLE).
S2, S3, S_fam get the same three-way label beside (information); S2 has no E axis, only M x b.
Reading of the orbit-structure question (frozen): if S1 SURVIVES but S2 and S3 do not, the split is carried by the
low-density rotators being low (CLU1 clue 1), not by dispersion support as such.

## 5. If SURVIVES: the simplest phenomenology, frozen as a prediction

Fit, one point per family (HUD, AGC 114905, FRIDA, MCQ, TDG, SPARC-R5, COMA, G10d) under M3 / E0 / b = 0:
residual = a + b_rot F_rot, F_rot = V_rot^2 / (V_rot^2 + 3 sigma^2) (rotation share of the kinetic support):
SPARC from V_flat and sigma_gas 10 km/s (assumed); HUD/AGC/FRIDA median V_rot with sigma_HI 8 km/s (H.CENTRAL);
TDG from Lelli's V_rot and sigma_HI; MCQ from V_cor^2 - V_rot^2 = 2 sigma^2; COMA 0 (no rotation measured);
G10d 0.1 (assumed, slow rotators; no committed V/sigma). Report a, b_rot, rms about the fit, and whether a single
F_rot term describes the families (rms <= 0.1 dex) or a second variable is needed (rms > 0.1).
Frozen predictions: dSphs and globulars (F_rot ~ 0): residual = a; S0 discs (F_rot 0.5-0.8): a + b_rot F_rot.
Not blind: the record already holds Pal 4 -0.29, NGC 2419 -0.11, Pal 14 -0.17 (CLU1) and the classical dSphs under
form B with own clocks +0.28 / +0.24 (KSD1); they are printed beside as a known check, not a hold-out. S0s are the
clean prediction.
If S1 does not SURVIVE, section 5 is not run.

## 6. Within-family hints: do they share the split's cause? (6 tests per footing, Holm at 0.05 within footing)

- W1a SPARC-G10a residual at the grader's Upsilon vs log M_b | log y (reproduces CLU1, -0.287 / -0.238).
- W1b the same at fixed Upsilon 0.5 / 0.7 (population-synthesis M/L).
- W2a SPARC bulge share F_bul = 0.7 V_bul^2 / (0.7 V_bul^2 + 0.5 V_disk^2) at the outermost point vs residual |
  log y, grader Upsilon (an orbit-structure proxy not built from g_obs).
- W2b the same at fixed Upsilon.
- W3a HUD residual vs inclination | log y (record; reproduces CLU1 -0.304).
- W3b the same with M3's colour stellar masses.
Words per test: SIGNIFICANT (Holm), SUGGESTIVE (raw p < 0.05), NOISE. Readings (frozen):
- SPARC mass trend = M/L-fit convention if W1a is SIGNIFICANT/SUGGESTIVE and W1b is NOISE or flips sign;
- SPARC shares the split's cause (orbit structure) only if W2a and W2b are both positive and at least SUGGESTIVE;
- HUD inclination trend is unaffected by M/L if W3a and W3b agree in word; it cannot be tested against orbit
  structure (q mixes thickness and inclination; a V/sigma feature for HUDs would be built from g_obs): NOT SEPARABLE.

## 7. Controls

- **K0**: at M0 / E0 / b = 0 the family medians equal CLU1's clu1.json values on both footings (|dev| <= 1e-9) and
  the HUD, COMA, G10d values equal the master CSV to its 4 printed decimals; E0's Coma g_obs equals the table's lgobs
  to 0.01 dex (Wolf identity check).
- **K1 planted split**: demean every family (split 0), plant +0.40 on D families: S1 recovered within 0.10 of 0.40 and
  SURVIVES; planted 0: S1 / sigma < 2.
- **K2 family-label null (one point per family)**: the 8 family medians (HUD, AGC, FRIDA, MCQ, TDG, SPARC-R5, COMA,
  G10d) at M0; all 28 ways to call 2 families "D"; exact p = rank of the observed D pair's mean-minus-rest among 28
  (smallest possible 1/28). Plus a within-family shuffled null for section 6: 200 shuffles of residuals within each
  family; pass if <= 10 / 200 give any Holm survivor.
- **K3 Jeans check**: the E3 solver in Newtonian gravity on a Plummer sphere returns the analytic isotropic
  sigma to 1 %, and Wolf's estimator on its own beta = 0 output returns M(r_1/2) within 10 %.
- **MUTATE** (`--mutate`): COMA residual signs flipped; K0 must fail and the run exits 1.
- **Lean**: certificate on the bookkeeping (grid cell count 108 per footing; count of cells with S1/sigma > 2 from the
  printed integers; words from the frozen rules; Holm survivors over 6); false twin claiming one more passing cell
  must fail.

## 8. By-hand guess (before any number)

- M/L conventions cannot close it: the R side is gas-dominated (HUD f_g ~0.85), so M_* barely moves form B; COMA would
  need ~4x more stellar mass. S1 SURVIVES on both footings, ~0.7-0.8 dex, near 3-4 sigma; the Jeans beta bracket moves
  COMA by ~0.1.
- S2 (ellipticals vs SPARC at high y) does not survive Salpeter (~+0.07). S3 (COMA vs low-y SPARC) ~+0.3, SURVIVES
  or UNDECIDED. So the split is mostly the low-density rotators being low, plus COMA high.
- K2 exact p = 1/28 (COMA, G10d are the top two medians).
- W1a SIGNIFICANT, W1b NOISE (M/L-fit convention); W2 NOISE; W3a = W3b SUGGESTIVE.
- If section 5 runs, a single F_rot term fails (SPARC and HUDs both rotate, 0.5 dex apart): rms > 0.1.

Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
