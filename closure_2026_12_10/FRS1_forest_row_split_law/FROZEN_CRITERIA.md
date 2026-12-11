# FRS1 frozen criteria: the forest row re-derived with the action's own growth law (stage 1, matter level)

2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Cold dark energy. Committed alone, before any script or number of this lane.
`X22/` = rebuild_2026_10_22/X22_cosmic_dust_window, `CTS1/` = closure_2026_12_10/CTS1_clock_time_stiffness_regrade.

## 0. Question

The audit WID1 (closure_2026_12_10/WID1_where_it_dies) finds that the forest row (stiffness mu >= 17.0 per Mpc at
z 2; as a comoving Jeans wavenumber k_c >= 5.67 to 14.2 per Mpc) is a forcing input in about 19 mechanism lanes and
was derived with a single-fluid growth factor on one trajectory, never with the split law that CTS1 proved to be
the action's own linear growth law. Question: with the split law in place of the single-fluid factor, and the
record's own matter-level forest class otherwise unchanged, from which k_c on does a cold part with a constant
comoving Jeans wavenumber (mu = k_c (1 + z)) stop failing the forest class?

This is stage 1 only: linear matter level. It cannot say what the flux requires (section 5).

## 1. Object (fixed)

- Grower: X22's (`X22/x22_cosmic_dust_window.py`, function `grow`, lines 487-504), y = (delta_c, delta_c',
  delta_b, delta_b') in ln a. Single-fluid arm: the cold row as X22 has it, `src - J*y[0]`. Split arm: the cold
  row is `SRC*Oma*(FC*y[0]/(1 + jeans) + FB*y[2])`, jeans = (k/(a mu))^2; the baryon row keeps `src` (CTS1's arm
  S, `CTS1/cts1_grade.py:27-28`; CTS1.lean: the carrier holds m/(k^2 + m), baryons and light feel all of the charge).
- Members: jeans = (k_h h / k_c)^2 set directly, constant in time, k_h in h/Mpc, k_c in per Mpc, h = 0.674 (X22's);
  k_c = 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 4, 5.67, 8, 10, 14.2, 20, 30, and the control 1e4.
- Harness H1: X22's exactly (flat LCDM, Omega_m 0.3137, no radiation, a_i = 1e-3, delta = delta' = a_i for both
  fluids, baryons free from a_i). Harness H2: CTS1's (its `solve_gen` with the background it loads: radiation
  included, a_i = 1/3401, baryons held until a = 1/1091), with the stiffness history mu(a) = k_c/a.
- Variables: (A) delta_m = FC delta_c + FB delta_b, the source of the potential that baryons and light feel: the
  graded one, like for like with the matter-level band. (B) delta_b, the gas: reported beside with the same rule.
- Class rule: X22's own, on T^2 = (delta/delta[dust run])^2 at z = 3 and z = 2, on the six L346 bins and
  k5 = 4.6199 h/Mpc. PASS: every bin in [0.8, 1.2] and T^2(k5) >= 0.9951884883 at both z. FAIL: T^2(k5) < 0.9, or
  worst bin < 0.5, or any bin > 2.0 (the last clause is in X22's code, line 157, not in its frozen text; kept).
  UNDECIDED otherwise. As in X22, UNDECIDED counts as not FAIL.
- A member's graded class is the worse of its H1 and H2 classes on (A) in the split arm (FAIL worse than
  UNDECIDED worse than PASS). k* is the smallest grid member (control excluded) such that it and every larger
  member are not FAIL. The same is reported for the single-fluid arm and for variable (B), as information.

## 2. Known answers (all must pass before any member is graded; else NOT EVALUABLE)

- KA1 single-fluid arm, H1, X22's trajectories p = 0, 1, 1.5, 2, 3 on both footings: classes and printed values
  equal `X22/x22_cosmic_dust_window.out` lines 58-64 and 68-74 (T^2(k5) at z 3 / z 2 to 3 decimals; R_sigma8 to 4).
- KA2 dust (jeans = 0), H1, both arms: delta_m(z 0) = 0.787089 to 1e-6; T^2 = 1 exactly in both harnesses.
- KA3 the split line in H2 with CTS1's own E-host histories: T^2(1 h/Mpc, z 0) = 0.942 at mu 0.3149 and
  0.972 / 0.963 at mu 1.00 / 0.765; single-fluid 0.582 and 0.951 / 0.918; to 3 decimals (`CTS1/cts1_grade.out:23-31`).
- KA4 one parametrisation, two routes: single-fluid arm, H1, the member k_c = 100 h sqrt(1.5 Omega_c0)/190.0 set
  through jeans equals X22's p = 0 canonical row: R_sigma8 0.5682 to 4 decimals, T^2(z 0) at k = 0.1 / 1 / 10 h/Mpc
  0.612 / 0.000 / 0.000 to 3 decimals.
- KA5 stiff limit of the split law: Einstein-de Sitter test (Omega_m = 1, H1's equations), jeans = 1e8: the late
  growth rate d ln delta_m / d ln a equals the positive root of p (p + 1/2) = (3/2) mu_+,
  mu_+ = (f_b + sqrt(f_b^2 + 4 f_b f_c))/2, to 1e-3 (lead's hand value 0.6095 for f_b = 1/6.364); the test may
  integrate beyond a = 1 so that the decaying modes fall below the tolerance.
- KA6 control k_c = 1e4: T^2 within 1e-3 of 1 at every bin, both z, both harnesses, both arms, class PASS.

## 3. Mutations (separate outputs `frs1_num_MUTATE.out`, `.json`; each must bite)

- M1 the baryon row of the split arm given the cold row's source (the carrier share): KA3's 0.942 moves by more
  than 0.01.
- M2 unit slip, jeans = (k_h / k_c)^2 without h: KA4 fails its tolerance.
- M3 the split arm's `1/(1 + jeans)` replaced by `(1 - jeans)`: every member's class equals the single-fluid
  arm's (the two arms differ by that line only).

## 4. Words (stage 1)

- **FOREST ROW HOLDS AT MATTER LEVEL (split law)** if k* >= 5.67.
- **FOREST ROW LOOSENS, STILL BINDS (split law; matter level)** if 1 < k* < 5.67.
- **FOREST ROW MOVES INTO THE GALAXY-COMPATIBLE RANGE (split law; matter level; a hit awaiting the flux-level
  re-grade, not a pass)** if k* <= 1. ("Galaxy-compatible" is WID1's arithmetic, k_c at most about 0.7 to 1; it is
  not graded here.)
- **NOT EVALUABLE** if a known answer fails, a mutation does not bite, or the graded classes are not monotone in
  k_c (a FAIL above a member that is not FAIL).
- Printed beside, no word: k* in each harness separately; k* of the single-fluid arm; k* on variable (B); per
  member, T^2 on every bin and at k5 at both z, both variables, both arms, both harnesses.

## 5. Limits fixed in advance

- Matter level and linear. The class rule's band and warm-relic line are imported (X22's ledger: LCDM-processed
  reference, LCDM-calibrated cut); reading them on (B) is an extrapolation. The law is off at linear order on the
  mean, as the record takes it; whether the law acts on the gas of a filament is not addressed.
- Both harnesses start after the member has been stiff for some time and normalise to their own dust run from the
  same start, so suppression before the start is not included: both are optimistic for the members in that
  respect, H2 less so. Backgrounds are X22's and CTS1's, not a derived one.
- One family only (constant comoving k_c). Nothing about galaxies is graded; WID1's table is not re-graded.
- Stage 2 (flux level against the DESI DR1 one-dimensional flux power on disk) will be frozen in a separate
  addendum before any flux number, for k_c = 0.7, 1, 5.67 and the control whatever stage 1's word is. It is not a
  light job (the record's flux pipelines take 1 to 8 thread-hours and need a bracket on the gas smoothing scale)
  and will not start while another large job runs. Until it is graded, no word of this lane says what the forest
  data require.

## 6. Disclosed before freezing

- No number for any member has been computed or seen by the lead or by the design reader (who re-ran only X22's and
  CTS1's own scripts: KA1 and KA3 values reproduced, X22 16 s, CTS1 about 3 min, one thread).
- Hand estimates, lead's and WID1's: in the stiff limit the split law grows as a^0.61 against a^1 for dust and
  about a^0.29 for baryons alone, so over a factor 275 in a a fully stiff mode keeps about 0.01 of the dust
  power. The lead expects FAIL for k_c <= 1 and one of the first two words; the split arm should sit between the
  single-fluid arm and dust.
- The record's row came from a different trajectory (X22's p = 3, cold early and warming late), so k* for the
  constant-k_c family may also come out above 5.67; that is the first word, with k* printed.

## 7. Files

`frs1.py` (numpy / scipy; one thread; nice -n 15; deterministic; wall time to the screen only; reads X22's and
CTS1's files read-only and writes only in this folder), `frs1.out`, `frs1.json`, `frs1_num_MUTATE.out`,
`frs1_num_MUTATE.json`, `run_frs1.txt`, `NUM_RESULT.md`. `python3 frs1.py` exits 0 only if KA1 to KA6 pass;
`python3 frs1.py --mutate` exits 0 only if M1 to M3 bite.
