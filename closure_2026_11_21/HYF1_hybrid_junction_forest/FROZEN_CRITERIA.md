# HYF1 FROZEN CRITERIA: the hybrid junction H at the clock's 2nd and 3rd caustics, graded on the forest at flux level

2026-11-21, written before any script of this lane exists and before any number of this lane is computed. Scratch
TEST lane, untracked (owner commit freeze until Gaia DR4); nothing is committed or pushed. Not blind: the lead has read
BJ1's and XJ1's flux-level grades and JNC1's accounting. Adopts nothing, relabels nothing, registers nothing. Cold dark
energy is a gravitating field component, never a particle. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(a0 = 1.1312e-10 m/s^2) are graded separately and never pooled. kappa = 1/2 and the share 5.41 are FITTED. Rule 6 is a
candidate, NOT ADOPTED. A HOLDS is a post hoc hit awaiting a blind re-grade, not a pass of the theory.

## 0. What was read before this freeze (no new number)

JNC1 (`closure_2026_11_21/JNC1_which_junction/`: RESULT.md, FROZEN_CRITERIA.md section 2 item U, jnc1_account.py
`row_h`, jnc1_account.out); BJ1's build-B harness and its flux-level grade (`closure_2026_11_14/BJ1_charge_budget_junction/`:
bj1_lib.py, bj1b_run.py, run_b.sh, bj1b_grade.py, bj1b_grade.out, logs/run_b_a.log, FROZEN_CRITERIA.md section 2);
XJ1 (`closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/`: xj1_lib2.py, xj1b2_run.py, run_b2.sh,
xj1b2_grade.out and .json, RESULT.md notes of 2026-11-14 15:31 and 21:20); FWN1R's `realise` (fwn1r_lib.py).

Stored values that this lane must reproduce or compare with (read, not recomputed, before this freeze):
- XJ1 Ec3 (exact junction at the third caustic), `xj1b2_grade.json`: canonical D 0.5120320154093372, SE 0.04886022258368881;
  alt D 0.6909636583048525, SE 0.05159464763197167; both FOREST ROW HOLDS AT FLUX LEVEL (no flag).
- BJ1 B2 / B3 (charge budget, second / third caustic): canonical 12.725 / 12.718, alt 14.829 / 14.802, all FAILS.
- XJ1 Ec2: canonical 1.2132, alt 1.648 (HOLDS; alt FRAGILE lam_x0.5). XJ1R blind: Ec2 1.553 / 1.660, Ec3 0.760 / 1.141.

## 1. The layout H (JNC1's definition, frozen in JNC1 FROZEN_CRITERIA.md section 2 item U, unchanged)

FRZ1's halo model as BJ1 and XJ1 use it: C_B(r) = M_B - Bar (mode "B", the law's layout), C_R(r) = M_R - Bar (mode
"Rb", the reference), C_tot = C_R(r_ta). R_k = XJ1's caustic reader (`xj1_lib2.rsurf_com`, column 6 for k = 2, 7 for
k = 3, capped at r_ta); R_zv = the same reader, column 3 (FLD1's zero-velocity surface), capped at r_ta.

For a halo below v*(z), not in regime "L", with R_k > 0:
- C = C_B for r <= R_k (law unscaled);
- C = C_B(R_k) + t_h [C_R(r) - C_R(R_k)] for R_k < r <= R_h, t_h = [C_R(R_h) - C_B(R_k)] / [C_R(R_h) - C_R(R_k)];
- C = C_R for r > R_h;
- R_h = R_zv if R_zv > R_k, R_zv < r_ta and t_h >= 0; otherwise R_h = r_ta (H equals XJ1's exact junction on that row).
R_k and R_h are inserted as grid nodes through BJ1's `rows_at` (EXTRA nodes). Haloes above v*(z), in regime "L" or with
R_k <= 0 take the reference row (as BJ1 and XJ1 do). M = Bar + C. No factor multiplies the law.

Implemented as a minimal change in COPIES of BJ1's build-B files in this folder: `hyf1_lib.py` (bj1_lib.py with
`budget_fn` replaced by the H layout and the tables kinds "H", "HM", "K"), `hyf1b_run.py` (bj1b_run.py with the field
list changed), `run_b.sh` (BJ1's runner, names changed), `hyf1b_grade.py` (bj1b_grade.py with the cases, the known
answers and the words of this file). Box, realisation, gas, flux, seeds (0 to 3 in all 12 bins), brackets (anchors,
seeds 0 and 1), estimator, D, SE and gate are BJ1's / XJ1's unchanged (FWN1R's library, read-only).

## 2. Cases (fields built in every part)

- R: the reference (as BJ1 / XJ1).
- **H2**: H at k = 2. **H3**: H at k = 3. Both footings. These are the graded cases.
- **Ec3 (control)**: XJ1's exact junction at k = 3, built through XJ1's own `xj1_lib2.exact_fn` (kind "K", f 3), unchanged.
- **MU (MUTATE twin)**: H at k = 3 with the draw taken from R_k to r_ta instead of R_zv (R_h forced to r_ta). By
  construction this is XJ1's exact junction; it is not built as a separate field. Its profile is checked equal to Ec3's
  node by node (KA-H item e below); when that passes, MU's graded value is the Ec3 field's.
- At the anchors, the twin TWB = R + 2 (H3 - R) (BJ1's TW-B with B1 replaced by H3; replaced by XJ1's first-pass TW-B
  when H3's anchor statistic is below 0.05, as BJ1 does).

## 3. The gate and labels (BJ1's / XJ1's, unchanged)

Gate 4 at flux level: D = the 12-bin Delta chi^2 of the forest data (md5 33d7fc21bfd3d745ed71a0bbe80ca433), SE the
jackknife over 4 seeds. Labels: FOREST ROW HOLDS AT FLUX LEVEL if every known answer passes, both twins TW-A and TW-B
bite, the seed test KA-S and KA-M pass, and D + 2 SE < 4; FOREST ROW FAILS AT FLUX LEVEL if D - 2 SE > 4; else NO
VERDICT (cause named). FRAGILE (bracket names) if any of the six frozen brackets (lam_x0.5, lam_x2, gam_1.2, gam_1.6,
tau_x0.9, tau_x1.1) has its 12-bin estimate D x A_bracket / A_primary on the other side of 4 from D. The measured
smoothing range (lam_91.4, lam_138.6) is reported, PROVISIONAL, not a flag.

## 4. Lane words, per footing and per case k = 2, 3

- **HYBRID HOLDS THE FOREST AT CAUSTIC k** if the label of Hk is HOLDS (", FRAGILE (...)" carried);
- **HYBRID FAILS THE FOREST AT CAUSTIC k** if the label is FAILS (", FRAGILE (...)" carried);
- **NOT RESOLVED (caustic k): cause** otherwise (NO VERDICT, a known answer failing, run not finished).
If the MUTATE twin does not bite (section 6), every word carries "(MUTATE DOES NOT BITE: H not separated from XJ1 at
flux level)". Only the forest gate is graded: rotation curves and lensing are not graded for H here (H equals XJ1's
layout inside R_k; it differs beyond).

## 5. Known answers (all must pass before a HOLDS can be read; a failure is named in the label's cause)

Profile level (`hyf1_ka_tables.py`, light, run before any heavy part; output `hyf1_ka_tables.json/.out`):
- **KA-JNC (JNC1's accounting)**: on JNC1's grid (z 0, 0.3, 2.2, 3.0, 4.4; k 2, 3; every FRZ1 halo below v*, not regime
  "L", R_k > 0; both footings), this lane's H layout reproduces jnc1_account.out's twenty "| H distinct from XJ1 N, t_h
  a to b, R_h/R_k c to d" items as printed (same format string; exact text match), and the totals "H distinct from XJ1
  (R_h = R_zv < r_ta): 1541 of 1690" (canonical) and "1594 of 1790" (alt).
- **KA-H** (every halo, all 12 forest redshifts, both footings, k 2 and 3, through the same function the tables use):
  (a) C(r_ta) = C_tot to 1e-12 relative (total charge conserved inside r_ta); (b) C = C_B at every node r <= R_k,
  1e-12 relative; (c) C = C_R at every node r >= R_h, 1e-12 relative; (d) C non-decreasing: smallest step >= -1e-12
  C_tot; (e) MU (R_h forced to r_ta) at k = 3 equals `xj1_lib2.exact_fn` (kind K, k 3) node by node, same grid, 1e-12
  relative, and H at k = 2 forced likewise equals exact_fn at k = 2; (f) haloes above v*(z) have the reference row exactly.
Flux level (in the grader):
- **KA-CTRL (the control)**: this run's Ec3 graded D and SE equal the stored XJ1 values of section 0 to 1e-9 relative on
  each footing, and every primary part's Ec3 and R flux power equals XJ1's `parts_b2` file of the same (z, seed,
  footing) to 1e-9 relative at every k_v > 0.
- KA-R, KA-5, KA-C, KA-INF, KA-N, KA-F, KA-M, KA-K and the seed test KA-S as in BJ1's grader, unchanged (KA-B replaced
  by KA-H above).

## 6. MUTATE twin

MU's graded D is the control field's (KA-H e). **The MUTATE bites at k = 3 if |D(H3) / D(MU) - 1| > 0.01** on that
footing (the two are built on the same seeds, so seed noise largely cancels; 1 % is far above the rounding of the
pipeline). The difference is also reported in units of the larger SE. A twin that does not bite is reported and carried
into the words (section 4); it does not by itself change a label.
Separate outputs: `hyf1b_grade_MUTATE.json/.out` (MU and the twins TW-A, TW-B).

## 7. Expectations (before numbers)

H differs from XJ1 only beyond R_k, and at the forest redshifts it is distinct on every row (JNC1: 151 / 129 / 98 rows,
R_zv / R_k 3.5 to 9). XJ1's exact junction holds at both caustics; BJ1's over branch, which keeps the reference inside
the equal-charge radius, fails. H keeps the law inside R_k like XJ1 and returns to the reference at R_zv, closer in. Guess:
H3 HOLDS on both footings (65 %), H2 HOLDS on canonical (60 %) and is FRAGILE or fails on alt (50 %); D(H3) differs from
D(Ec3) by more than 1 % (70 %); control reproduces exactly (95 %).

## 8. Compute (preemptible)

One runner copy only (BJ1's run used one): `nohup nice -n 19 bash run_b.sh a`, one part per process (a part = one
(stage, z, seed) for both footings, one JSON file per footing), finished parts skipped on restart, SIGTERM stops
between parts (exit 75), BJ1's memory / disk / swap guards unchanged, pid file logs/run_b_a.pid, log logs/run_b_a.log,
marker run_b_a.done. 96 parts (48 primary, 48 bracket), about 2 to 2.5 h by BJ1's log. A one-part smoke test is run
first into a separate folder (smoke/), its time and memory reported; the grader is written into this folder and not
changed after the first heavy part exists. Amendments go to AMENDMENTS.md (POST HOC if written after numbers); this file
is never edited after hashing.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
