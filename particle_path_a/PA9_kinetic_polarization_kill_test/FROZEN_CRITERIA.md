PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA9 frozen criteria: kill test of the simplest "kinetic polarization" candidate (law modulated by the dark medium's dispersion)

Committed alone before any new number is computed. Lane id PA9 checked free (`ls particle_path_a/`; last commit
294e310c73). Later changes are dated entries in `DEPARTURES.md`, committed alone before use. Owner, coordinating chat,
2026-12-06, on a kill test of the simplest version of a pasted third-party candidate: "Yes, run it". Record data only, no
fetch. A pass here is not an adoption. kappa = 1/2 and 5.41 FITTED. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## 0. The candidate, and what is and is not tested

Pasted text (third party, not the record): a single-metric field equation in which the record's law is modulated by the
dark medium's velocity dispersion; static limit div[(1 - chi(x, s)) grad Phi] = 4 pi G rho, x = |grad Phi| / a0,
s = sigma_m^2 / v*^2, v* = 669 km/s. The same text later argued (toy calculations, NOT relied on here) that the version
built on the medium's own velocity is unstable and that its escape is an independent vector field; the static
phenomenology graded below is the same for both, so only the phenomenology is graded, on record data.

**Where 669 km/s comes from.** Targeted looks for "669 km" / "v* = 669" in the record (`closure_2026_12_05/` FMC1, FMC2,
FCL1, RTS1, NIS1 markdown; `closure_2026_11_06/QX20_failure_ladder`; `closure_2026_11_19/CDT1_...`; README.md;
STANDING.md) found nothing. 669 km/s is used as **the pasted text's number**, not a record value.

**Assumed, not tested.** (i) The medium is at rest and steady in each bound system, so its dispersion is set by the
system's own well: sigma_m^2 = V_c^2 / 2 (isothermal virial reading), hence s = V_c^2 / (2 v*^2). (ii) The dark medium's
own density inside bound systems is set to zero (the version with the cosmological density inside galaxies is the
double-counting case and is NOT graded). (iii) The well depth is read at the system's characteristic radii (section 2).
The Solar System and wide binaries are NOT graded.

**NOT BLIND.** Known before this file: the class misses of the law (SPARC about 0; gas-rich UDGs about -0.65 canonical /
-0.69 alt; AGC 114905 -0.73 / -0.77; X-ray ellipticals +0.210 / +0.189; X-COP law-only point mean +0.467 / +0.435,
QX20); SVO1's result (NO LISTED VARIABLE; SAME INPUT, DIFFERENT MISS at matched g_N); CDT1's matched result (the faint
class against SPARC at matched M_b and R / r_M, -0.64 dex). Part 1's outcome for D against U is therefore expected. Also
known analytically before any number: for s >= 0 both forms below raise the prediction wherever g_law > g_b, so a class
whose law residual is negative (U) can only move further from zero. That U fails for every s >= 0 is expected.

## 1. Footings and classes

canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2; each class uses its own source lane's a0 value (the PA5 /
Q8 grader 9.3603e-11 / 1.1312e-10; CDT1 / QX18 / QX5 9.360324825e-11 / 1.1312035414e-10). Computed and worded
separately, never pooled.

Residual r = log10(g_obs / g_model) per system (positive = model predicts too little).
- **D (discs).** Part 2: the full T2.SPARC gate (175 SPARC galaxies, PA5's `fit_mean` / `pool` grader over the 91
  Upsilon values, imported read-only through PA7's `pa7.py`, nothing in PA5 / PA7 written), law = the record's form B as
  `pa7.formB` grades it, nu(g_b / a0) g_b x 10^Tf (Tf = the rule-6 / P9 term carried unchanged; s does not enter Tf).
  Part 1: SVO1's 153 per-system D rows (UDP1 "R5 SPARC control", last three rotmod points), r, X2, X3 and error s as
  SVO1 builds them (`svo1.py` executed read-only up to its statistics section).
- **U (gas-rich ultra-diffuse).** SVO1's 106 rows: 105 ALFALFA HUDs (W50 / (2 x 0.866), one assumed tilt, HIW1's
  central correction as CDT1 applies it) + AGC 114905. Points (R, g_N, g_obs) from CDT1's `rowgeom`; residual = mean over
  points of log10(g_obs / g_model) + the row's HIW1 shift. Error = SVO1's s (UDP1's s_B, floor 0.05).
- **E (ellipticals).** QX18's 7 Humphrey+2006 X-ray ellipticals, Kroupa, gas neglected; points at 2, 4, 8 Re with
  g_N = G M_star(<r) / r^2 and g_obs = G M_obs(<r) / r^2 from QX18's mass models (executed read-only through SVO1).
  Error = SVO1's s (class galaxy-to-galaxy SD, floor 0.05).
- **C (clusters).** X-COP per-system inputs on disk, loaded by QX5's `xcop()` (executed read-only as QX20 does): points
  at 0.1, 0.2, 0.3, 0.5, 0.7 R500 where available, g_N = G M_b(<r) / r^2 (gas + stars), g_obs = G M_obs(<r) / r^2.
  Law-only, WITHOUT the adopted cold share, as instructed. Per-system residual = mean over its points. Per-system error
  = the class's galaxy-to-galaxy SD of the s = 0 residual, floor 0.05, fixed at s = 0 per footing and kept for every form.
  If `xcop()` returns no systems, C is NOT EVALUABLE.

Law: g_law(g_N; a0) = g_N nu(g_N / a0), nu(y) = 1/2 + sqrt(1/4 + 1/y) (the simple form used by Q8, CDT1, QX18, QX5).

## 2. Part 2 forms (zero free parameters)

s = V_c^2 / (2 v*^2), v* = 669 km/s, V_c^2 = the mean over the system's characteristic radii of g_model(r) x r, where
g_model is the form's OWN prediction (never the observed speed). Characteristic radii: D the last three rotmod radii of
the curve (per Upsilon column of the grader); U the graded radius; E 2, 4, 8 Re; C the graded X-COP radii.
Fixed point: s_0 = 0, s_{k+1} = V_c^2(s_k) / (2 v*^2), stop at |s_{k+1} - s_k| < 1e-10, at most 500 iterations. A system
without a fixed point is listed as NO FIXED POINT and its class reads KILLED (NO FIXED POINT).
- **S1:** a0 -> a0 (1 + s) inside the law: g = g_N nu(g_N / (a0 (1 + s))) [x 10^Tf in D].
- **S2:** g = g_N + (g_law - g_N)(1 + s), g_law as above [x 10^Tf in D].

Gates: D by T2.SPARC (pooled weighted rms <= 0.0660 and 0.50 <= U_median <= 0.80); U, E, C each by |weighted class mean
residual| <= 0.15 dex, weights 1 / s_i^2. Word per footing per form: **SURVIVES THE GRADED CLASSES** (every evaluable
class passes; NOT EVALUABLE classes named beside it) / **KILLED** (naming the failing classes) / **NOT EVALUABLE** (D not
evaluable, or a form-level control fails).

Controls (a class failing its control is NOT EVALUABLE for that footing):
- s = 0 reproduces the law: D rms within 1e-6 of PA7's KA1 0.056047 / 0.055826; U and E weighted class means within
  0.02 dex of the weighted means of SVO1's r column; C point mean within 0.02 dex of QX20's KA X +0.467499 / +0.434523.
- v* x 3 must change the hot-class numbers: for each form, the E and C weighted class means at 3 v* must differ from
  those at v* by at least 0.001 dex, else that form's word is NOT EVALUABLE (control).

## 3. Part 1, form-free (law residuals, s = 0)

Any response depending only on the baryons, g = H(g_b, R) (which covers every chi(x, s) whose s is set by the system's
own well at its characteristic radius), gives the same residual to systems matched in both X2 = log10(g_N / a0) and
X3 = log10 R_c. X2, X3: D, U, E as SVO1 defines them (per footing); C X2 = mean over its points of log10(g_N / a0),
X3 = log10 of the mean graded radius (kpc).

A system of class A is matched to class B if some B system lies within 0.2 dex in X2 AND within 0.2 dex in X3. For
every class pair with at least 5 matched systems on each side: difference of weighted mean residuals (weights 1 / s^2;
error = max(formal, sample SD / sqrt n), SVO1's rule) with the combined error of both sides. DIFFERENT if |difference|
> 0.10 dex and >= 2 combined sigma. Word per footing: **SAME BARYONS, DIFFERENT MISS** (some evaluated pair DIFFERENT)
/ **NOT SHOWN** (pairs evaluated, none DIFFERENT) / **NO OVERLAP** (no pair reaches 5 + 5).

Controls (seed 20261208; any misbehaving control makes the word NOT EVALUABLE (control)):
- shuffle: for each evaluated pair, 200 permutations of the class labels among the pooled matched systems (sizes kept);
  behaves if at most 5 % of permutations read DIFFERENT, for every pair.
- planted single-valued H: every system's residual replaced by 0.36 X2 + N(0, s_i) (0.36 = SVO1's across-class beta on
  X2); must read NOT SHOWN.
- planted class offset: the planted H plus +0.30 dex on the first class of each evaluated pair; that pair must read
  DIFFERENT.

## 4. Information only, labelled POST HOC

- v* fitted on a seeded (20261208) random half of the hot systems (E and C pooled, footings separate) by minimising the
  squared weighted mean residual of that half over 400 log-spaced v* from 100 to 20000 km/s, per form; scored on the
  other half (weighted mean residual).
- The s each class actually spans (min, median, max) per form and footing at v* = 669 km/s.

## 5. Unlike-baryons condition (owner 2026-12-06), stated and checked

The medium must be unlike baryonic matter: not standard-model baryons, no electromagnetic or strong interaction, not a
mirror copy of ordinary matter. Checked against the candidate as specified: its only coupling is gravitational, through
chi in the field equation; it carries no electromagnetic or strong charge and no mirror-sector content. Checked by
reading the specification, not by a measurement; restated in RESULT.md.

Words: never "confirms, supports, rules out, proves, favours, closes, derived". Any miss is read twice at equal strength
(law reading and data reading). Any comparison of two measured numbers uses the combined error of both.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
