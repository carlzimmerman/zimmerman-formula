# FRS1 stage 2 frozen criteria: the forest row at flux level, relative to dust, on the DESI DR1 flux power

2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Cold dark energy. Committed alone, before any flux number of this lane.
`FRZ3R/` = closure_2026_11_12/FRZ3R_blind_flux_forest_regrade (its `READING.md` sections 2, 3, 6 are the build reused
here); stage 1 = this folder's `FROZEN_CRITERIA.md`, `frs1.py`, `VERDICT.md`.

## 0. Question, and what has been seen

Stage 1 (matter level, pushed) found every member with a constant comoving Jeans wavenumber k_c up to 20 per Mpc in
class FAIL and 30 UNDECIDED, on a matter-level class rule whose band and warm-relic line are imported. Question here:
against the DESI DR1 one-dimensional flux power itself, relative to dust built the same way, from which k_c on is a
member no longer excluded, and does that answer survive the gas thermal state being free?

Seen before freezing: all of stage 1's numbers (T^2 of every member at z 3 and z 2); FRZ3R's frozen reading, code
and result (its flux Delta chi^2 moved by factors 10 to 34 under its gas-smoothing bracket and its builds differ by
factors 77 to 165). No flux number of any member has been computed or seen.

## 1. Members and transfer (fixed)

- Members: k_c = 0.7, 1, 5.67 (named in stage 1's criteria), 14.2, 30, 100, 300 per Mpc, and the control 1e4.
  The four added members are there to locate the threshold; stage 1 fixed only the first three and the control.
- Transfer: stage 1's grower, split arm, harness H2 (the early start), h = 0.674 for the member definition, on a
  log grid of at least 100 wavenumbers from 0.05 to 400 h/Mpc at each of the 12 DESI redshift bins. Primary variable:
  (B), T^2_B = (delta_b / delta_b[dust])^2, the gas. Above the grid's last node T^2 is held at its last value.

## 2. Fields, gas, flux, statistic (fixed)

- Reference field R: a lognormal field from FRZ3R's `lognormal_smooth` with target power P_lin(k, z), the linear
  spectrum FRZ3R uses (CFG556's no-wiggle form at sigma8 0.811 times D(z)^2). Member field M: the same function, the
  same white noise, target P_lin T^2_B. No haloes in either. Box L = 20 Mpc/h, N = 384, seeds 0 and 1 at all 12 bins.
- Gas, FGPA, thermal broadening, mean flux, skewers, P1D, velocity scale: FRZ3R `READING.md` section 3 unchanged
  (lambda_P = 79 comoving kpc; gamma 1.5, T0 1e4 K; real space; mean flux tuned per field to the same F_bar(z);
  every grid line along one axis).
- R_F(k_v) = P1D(M) / P1D(R) per seed; graded R_F = mean of the per-seed ratios.
- Statistic and gate (FRZ3R's, unchanged): at every DESI DR1 point r = R_F interpolated as FRZ3R does;
  d = (r - 1) P_data; Delta chi^2 = d C^-1 d with the full covariance; gate Delta chi^2 <= 4; all 12 bins.
  Footing-independent at this order (a member is defined by k_c; the law is off on the mean, as the record takes it).

## 3. Two readings, both frozen, both printed

- **Reading F (thermal state known and the same in both fields):** section 2 as it stands. This is FRZ3R's gate,
  like for like with the record; the member classes and the stage word are set on it.
- **Reading T (thermal state free, anchors only):** at z 2.2, 3.0, 4.4, seed 0, for members 5.67, 14.2, 30, 100: the
  member's flux is recomputed on the grid lambda_P x {0.25, 0.5, 1}, T0 x {0.5, 1}, gamma {1.2, 1.5} (12 points, per
  anchor independently) against the reference at the fiducial state; Delta chi^2_T = the sum over the three anchors of
  each anchor's minimum own-block Delta chi^2. Gate: Delta chi^2_T <= 4. Printed beside reading F's value on the same
  three own blocks and seed. The grid is generous and PROVISIONAL (it lets the member's gas be colder and less
  smoothed than the reference's, the direction that hides a cut); it sets no class.

## 4. Known answers (any failure: NO VERDICT)

- (a) T^2 = 1 through the same path: R_F = 1 exactly at every mode and Delta chi^2 = 0 (each anchor, each seed);
  the gate returns 0 at r = 1; the DESI archive md5 is 33d7fc21bfd3d745ed71a0bbe80ca433.
- (b) matter level of the same fields: the 3-D power ratio M / R of the unsmoothed fields (FRZ3R's `pk3d`, seed mean)
  at k = 1, 3, 5 h/Mpc at each anchor within 0.02 + 0.25 |T^2_B - 1| of T^2_B, every member.
- (c) control k_c = 1e4: |R_F - 1| < 1e-3 at every mode in the DESI range of every bin, and Delta chi^2 < 0.04.
- (d) |<F> - F_bar| <= 1e-4 in every field and variant with the exponential flux.
- (f) tie to stage 1: this stage's transfer code gives stage 1's T^2 on variable (A), harness H2, split arm, at k5
  and the six bins, z 3 and z 2, for every stage-1 member reused here, to 1e-6 of `frs1.json`.

## 5. Mutations (anchors, seed 0; separate outputs `frs1_flux_MUTATE.out`, `.json`; each must bite, or NO VERDICT)

- M1 cut doubled in the log (T^2_B replaced by its square) for member 14.2: the anchor Delta chi^2 (sum of the
  three own blocks) rises by a factor of at least 1.5.
- M2 the control's member field built on a different white noise from its reference (seed 1 against seed 0):
  the anchor Delta chi^2 exceeds 4.
- M3 unit slip (k_c read in h/Mpc) for member 14.2: the anchor Delta chi^2 changes by a factor of at least 1.25.

## 6. Brackets (anchors, seed 0 unless said; ratio rule as FRZ3R section 6)

lambda_P x 0.5 and x 2; lambda_P = 100 proper kpc; gamma 1.2 and 1.6; mean flux with tau_eff x 0.9 and x 1.1;
peculiar velocities on (FRZ3R's function, each field's own Gaussian); the cut applied to the Gaussian's power
instead of the lognormal field's target (the Gaussian has power P_lin T^2_B and is then exponentiated; reference
built the same way); variable (A) in place of (B); harness H1 in place of H2; resolution N = 256 (seeds 0 and 1).
A bracket's 12-bin value = Delta chi^2(primary, 12 bins) x [Delta chi^2(bracket) / Delta chi^2(primary)] on the
three anchor own blocks, same seeds. Known answer (b) is not required of the Gaussian-cut bracket.

## 7. Classes and words

Per member (reading F, 12 bins, seed mean):
- **EXCLUDED AT FLUX LEVEL**: Delta chi^2 > 4 and every bracket > 4.
- **EXCLUDED AT FLUX LEVEL, FRAGILE**: Delta chi^2 > 4 and some bracket <= 4 (named).
- **NOT EXCLUDED AT FLUX LEVEL** (not a pass: a relative statistic on a lognormal build), with FRAGILE if any
  bracket > 4 (named).
- **NOT RESOLVED**: the two seeds' own 12-bin values fall on opposite sides of the gate.
- Printed beside, members 5.67 to 100: Delta chi^2_T, and the tag THERMALLY DEGENERATE AT THE ANCHORS if
  Delta chi^2_T <= 4 while reading F's anchor value exceeds 4.

Stage word, with k*_flux the smallest member (control excluded) such that it and every larger member are NOT EXCLUDED:
- **FOREST ROW HOLDS AT FLUX LEVEL (split law; lognormal build; relative to dust)** if k*_flux >= 5.67, or if no
  member but the control is NOT EXCLUDED (then "k*_flux above 300" is printed).
- **FOREST ROW LOOSENS AT FLUX LEVEL, STILL BINDS** if 1 < k*_flux < 5.67.
- **FOREST ROW MOVES INTO THE GALAXY-COMPATIBLE RANGE AT FLUX LEVEL (a hit awaiting an independent build, not a
  pass)** if k*_flux <= 1.
- Suffix **FRAGILE** if the k*_flux member or the largest excluded member carries FRAGILE.
- **NO VERDICT** if a known answer fails, a mutation does not bite, the classes are not monotone in k_c, or the
  k*_flux member or the largest excluded member is NOT RESOLVED. The numbers are then printed ungraded.
- Printed beside, no word: k*_T, the same threshold with reading T's gate on the four members it covers.

## 8. Compute plan (frozen)

One job, `nice -n 19`, 4 threads, a part file per (stage, z, seed), SIGTERM stops between parts, a done-file at
the end; big arrays are not kept. Order: (1) primary, 12 bins, seeds 0 and 1; (2) mutations; (3) brackets other
than resolution; (4) reading T; (5) resolution. The first part is timed and the projected wall time is written to
the run log before the rest starts. If the projection exceeds 10 hours, stages are dropped in reverse order and
reported as not computed; a class then names the brackets it lacks. Not started while another large job runs.

## 9. Limits fixed in advance

- A relative statistic: it assumes dust with the fiducial gas state describes the data; the record's absolute
  dust fits are NOT DIAGNOSTIC (1864.2 / 690, 424.0 / 327), so nothing here is an absolute fit, and reading F has no
  nuisance marginalisation (stricter on the members than a fit that floats the thermal state; reading T is the
  bracket on that).
- A lognormal build, not hydrodynamics: the target is the linear spectrum, so the reference has less small-scale
  power than a nonlinear field, and forcing the cut onto the lognormal field's own power overstates how much of a
  linear cut survives collapse (the Gaussian-cut bracket is the other reading). lambda_P and the mean flux are
  PROVISIONAL, as in FRZ3R.
- The gas is taken to follow plain gravity of the charge above lambda_P; whether the law acts on the gas of a
  filament, and which branch that gas is on, is not addressed. One family only (constant comoving k_c). Nothing
  about galaxies is graded.

## 10. Disclosed before freezing

Hand estimate, lead's: members 0.7, 1 and 5.67 EXCLUDED by orders of magnitude (stage 1 leaves them 0.3 to 36 per
cent of the dust power at 4.6 h/Mpc); 14.2 and 30 EXCLUDED; 100 near the gate (a cut of a few parts in a thousand
against 755 points with errors of a per cent or two); 300 NOT EXCLUDED. Expected word: FOREST ROW HOLDS AT FLUX
LEVEL, k*_flux between 30 and 300. The lead does not expect the third word. Reading T may put k*_T lower; by how
much is not guessed.

## 11. Files

`frs1_flux.py` (functions copied from FRZ3R's `frz3r_core.py` and `frz3r_grade.py` with the source named; stage 1's
grower imported or copied from `frs1.py`; reads other lanes read-only; writes only in this folder), `flux_parts/`,
`frs1_flux.out`, `frs1_flux.json`, `frs1_flux_MUTATE.out`, `frs1_flux_MUTATE.json`, `run_frs1_flux.txt`,
`FLUX_RESULT.md`.
