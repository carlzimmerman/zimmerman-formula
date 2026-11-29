# ESW1 RESULT: the early switch (k = 1, the fold) for the clock's count-switched stiffness (2026-11-23)

Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed, pushed or downloaded; no file outside
this folder edited (CLA4's and HYF1's scripts copied here; other lanes' runs, parts and grade files read only). Criteria
`FROZEN_CRITERIA.md`, sha256 605d5cb38d13da4554cb440091866065d9dc72579701d5221987aebb894d2cc3, frozen 2026-11-23T01:14:57Z
before any script or number of this lane. Scripts hashed in `SCRIPTS_SHA256.txt` (01:20:46Z) before any production part of
part B. One amendment (A1: operational and reporting only). Not blind (CLA2-4, HYF1, JNC1, CPF1, CSK1, RRG1, XJ1 read).
Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled.

## 1. Lane word

| | canonical | alt |
|---|---|---|
| **lane word** | **FOREST HOLDS BUT DWARFS SHORT** | **FOREST HOLDS BUT DWARFS SHORT** |
| A (dwarf delivery at k = 1) | DWARFS SHORT (4 of 4 cells SHORT) | DWARFS SHORT (4 of 4) |
| B (hybrid H1 on the forest) | FOREST ROW HOLDS AT FLUX LEVEL, not fragile | FOREST ROW HOLDS AT FLUX LEVEL, not fragile |
| known answers | all pass (A: KA-A1..A4; B: all 12 incl. KA-CTRL, KA-K3) | all pass |
| MUTATE | MU-A1 (supply x 2.5) -> OVERSUPPLIED: bites; B MU (draw to r_ta) -86 %, -12.9 SE: bites | MU-A1 bites; B MU -86 %, -11.8 SE: bites |

**Plainly.** Switching the stiffness on at the first crossing keeps the forest safe but does not fix the dwarfs.
- The fold is about 1.47 R_2 and the law's demand grows with radius about as fast as the delivered dust does. So at the
  finest softening D_1 is only 0.07 above D_2 at 9.4 and *below* it at 9.0, z 0. At no mass, redshift or footing does D_1
  reach 0.794.
- Every finer softening still lowers D_1 (-5 to -10 % per step R2 -> E3), as at k = 2, 3 (CLA3, CLA4). So the shortfall
  grows with resolution; it does not shrink.
- The hybrid at the fold puts 7.0x less change into the forest than XJ1's exact junction at the fold. Every frozen bracket
  holds. The record's open failure here is delivery, not the forest.

## 2. Step 0: record check (not ALREADY CLOSED)

- **Forest at the fold.** Graded before only under XJ1's *exact* junction (`closure_2026_11_14/XJ1_.../RESULT.md` line 47:
  E1 canonical 3.938 (0.263) NO VERDICT, alt 5.366 (0.390) FAILS) and on SLR1's sheet in CSK1 (`CSK1_.../RESULT.md`:
  "k = 1 FAILS AT H7 / H9" against the constant-f edges of FZS1's rescaled junction, which JNC1 says the action excludes).
  The hybrid at k = 1 had not been graded.
- **Dwarf delivery at k = 1.** CLA1-CLA4 and RRG1 cover k = 2, 3 only.
- **CPF1.** Its bound N(< R_fold) <= Q_ta <= 1.727 M_b already rules out the clock's own charge at k = 1 in the
  law-dominated regime (C_law(R_fold) > C_law(R_2)). That reading of the early switch is closed by CPF1, not by this
  lane. ESW1 grades the route-A reading (CMB-cold dust until the switch; MBS1), which CPF1 leaves open.

## 3. Part A: D_1 (k = 1) per mass / z / footing (exact MLX kernel, fixed map; each run at its own mass)

Rows: R_1 = R_fold (FLD1 column 2, equal to XJ1's shell column 5 to 0). At 9.4, z 0: R_1 is 60-70 kpc against
R_2 41-48 and R_3 32-38. The demand is RRG1's (k 2, 3 rows reproduced to 0).

| footing | log M_b | z | seeds | median D_1 at E3 (eps_c / 3.375) | mass-corrected | step R2 -> E3 | next step | median D_1 at R0 / R2 / N2b | D_2 / D_3 at E3 (median) | f_1 | cell |
|---|---|---|---|---|---|---|---|---|---|---|---|
| canonical | 9.4 | 0 | 6 | **0.766** | 0.689 | -5.3 % | 0.725 | 0.851 / 0.821 / 0.769 | 0.701 / 0.643 | 0.98 | SHORT |
| canonical | 9.4 | 0.3 | 6 | **0.703** | 0.695 | -8.0 % | 0.647 | 0.838 / 0.729 / 0.705 | 0.635 / 0.585 | 0.97 | SHORT |
| canonical | 9.0 | 0 | 4 | **0.482** | 0.450 | -6.6 % | 0.450 | 0.659 / 0.508 / - | 0.528 / 0.531 | 0.97 | SHORT |
| canonical | 9.0 | 0.3 | 4 | **0.486** | 0.593 | -9.7 % | 0.439 | 0.600 / 0.538 / - | 0.456 / 0.414 | 0.97 | SHORT |
| alt | 9.4 | 0 | 6 | **0.695** | 0.626 | -5.3 % | 0.658 | 0.773 / 0.745 / 0.699 | 0.636 / 0.583 | 0.98 | SHORT |
| alt | 9.4 | 0.3 | 6 | **0.638** | 0.631 | -8.0 % | 0.587 | 0.761 / 0.662 / 0.640 | 0.576 / 0.531 | 0.97 | SHORT |
| alt | 9.0 | 0 | 4 | **0.438** | 0.409 | -6.6 % | 0.409 | 0.599 / 0.462 / - | 0.479 / 0.482 | 0.97 | SHORT |
| alt | 9.0 | 0.3 | 4 | **0.441** | 0.539 | -9.7 % | 0.399 | 0.545 / 0.489 / - | 0.414 / 0.375 | 0.97 | SHORT |

- **Resolution trend at k = 1.** Every step lowers D_1 (seed means):
  - 9.4: R0 -> R2 -9 % (z 0) and -4 % (z 0.3); R2 -> E3 -5 / -8 %. N x 4 at R2's softening (N2b) moves it -0.4 % at z 0
    and -10 % at z 0.3.
  - 9.0: R0 -> R2 -16 / -11 %; R2 -> E3 -7 / -10 %.
  - Nothing in the trend points toward the band.
- **Per seed (9.4 z 0 E3, canonical).** 0.636, 0.689, 0.761, 0.770, 0.854, 0.785 (own log M_b 9.35-9.56). Only seed 21
  (log M_b 9.52) is above 0.794. At 9.0, z 0, the seeds give 0.415-0.592.
- **9.0 seed 3** is chaotic, as in CLA3: its own log M_b is 8.45 at R0, 9.12 at E3 and 8.40 at z 0.3 (E3). It is kept
  under the frozen draw-order rule. Without it the 9.0 medians would still be at most 0.59.
- **Flagged regrades (old kernel; reported only).**
  - CLA3, rung 0 only (A1): 9.4 median D_1 0.834 / 0.849 canonical (0.757 / 0.771 alt) at z 0 / 0.3; 9.0 0.657 / 0.598
    (0.598 / 0.544).
  - CLA2 9.4 (5 runs within 0.15 dex): 0.837 / 1.003 canonical.
  - All of these are rung 0. CLA4 showed finer softening lowers D by 15-30 %.
- **10.45 check** (CLA2's gate-passing draws 10, 13, 17; old kernel, rung 0): median D_1 0.955 / 0.942 canonical
  (0.867 / 0.855 alt) at z 0 / 0.3. **NORMAL IN BAND**: no oversupply past 1.26. Per run: 0.92-1.10 canonical.

## 4. Part B: the hybrid H1 (draw between R_fold and R_zv) on the Lyman-alpha forest, gate 4 at flux level

4 seeds x 12 bins; 96 parts (48 primary, 48 bracket).

| case | canonical D (SE); D + 2 SE | alt D (SE); D + 2 SE | label |
|---|---|---|---|
| **H1** | **0.5599 (0.0949); 0.7498** | **0.7656 (0.0624); 0.8905** | **FOREST ROW HOLDS AT FLUX LEVEL** (both) |
| control Ec1 (XJ1's exact junction at the fold, = E1) | 3.9378 (0.2629) | 5.3665 (0.3898) | NO VERDICT, FRAGILE / FAILS, FRAGILE (as XJ1 stored) |

- **Brackets (H1, 12-bin estimates).** None crosses 4, so H1 is not fragile.

  | bracket | canonical | alt |
  |---|---|---|
  | lam_x0.5 (largest) | 2.174 | 1.539 |
  | gam_1.6 | 1.509 | 1.804 |
  | tau_x0.9 | 0.673 | 0.935 |
  | tau_x1.1 | 0.473 | 0.637 |
  | lam_x2 | 0.020 | 0.022 |
  | gam_1.2 | 0.008 | 0.011 |
  | measured range lam_91.4 / lam_138.6 | 0.306 / 0.041 | 0.460 / 0.041 |

- **Control.** Ec1 reproduces XJ1's stored E1 D and SE to relative 0. Every part's R and Ec1 flux equals XJ1's first-pass
  parts_b to relative 0 (48 files per footing).
- **Against the other caustics.** H1 sits above HYF1's H2 (0.176 / 0.222) and H3 (0.063 / 0.075) and well inside the gate.

## 5. MUTATE and known answers

| check | result |
|---|---|
| KA-A1 rows: k 2, 3 against rrg1_budget.json (72 rows) | PASS, rel 0 |
| KA-A2: k = 2, 3 in place of k = 1 reproduces cla4_grade.json (160 values) | PASS, rel 0 |
| KA-A3: copied code re-runs CLA4 H 9.4 s0 R0 | PASS: D_1, D_2, D_3 identical to 0.0000 dex (bitwise-equal D on both z and footings) |
| KA-A4: setup, nbody and kernel copies byte-identical | PASS |
| MU-A1 (supply x 2.5; applicable) | DWARFS SHORT -> OVERSUPPLIED on both footings: **bites** |
| MU-A2 (S for H at 9.4; reported, not applicable) | DWARFS SHORT (unchanged, as expected for a SHORT word) |
| KA-H at k = 1 (all 12 forest z, both footings; (e) H1 forced to r_ta = exact_fn(COL_FOLD)) | PASS, worst 4.4e-16 |
| KA-JNC (JNC1's k 2, 3 items through the copied library) | PASS |
| KA-K3 (k = 3 in place of k = 1 reproduces HYF1; smoke part z 2.2 seed 0) | PASS: H3 and R flux equal HYF1's to relative 0; Ec1 equals XJ1's E1 to 0 |
| KA-CTRL, KA-R, KA-5, KA-C, KA-INF, KA-N, KA-F, KA-M, KA-K, KA-S | all PASS, both footings |
| B MU (H1 with the draw to r_ta = E1) | D -85.8 % (canonical, -12.85 SE), -85.7 % (alt, -11.80 SE): **bites** |
| TW-A / TW-B | bite (TW-B anchors x 3.08 / x 3.67) |

Cosmetic: the copied grader's KA_H line prints the source label "hyf1_ka_tables.json". It actually reads
`esw1_ka_tables.json` (k = 1). The label string was not edited.

## 6. Amendments

A1 (operational and reporting only; no rule, threshold, word or run list changed):
- `esw1_drive.py` was hashed after `SCRIPTS_SHA256.txt`.
- A sha label typo in two copied scripts was fixed before hashing.
- The flagged CLA3 summary line pools ladder rungs, so the rung-0-only values quoted in section 3 are used instead.

## 7. Compute (all stage logs)

- **B:** smoke part 110 s wall (peak RSS 11.4 GB by /usr/bin/time; physical footprint 2.2 GB). Full run 01:20:46-03:24:46
  UTC = **7,443 s (2.07 h)** wall: 96 parts, one runner, nice 19, under caffeinate -i. Peak RSS per part was 8.2-9.4 GB
  (`logs/run_b_a.log`). Nothing else of this lane ran. An unrelated lane's 12 CPU workers were running on the machine
  during the run.
- **A (GPU, `logs/spent_A.json`, `logs/nbody.log`):** 17 jobs, **4,955 s (1.38 h)**, one at a time, nice 19, under
  caffeinate -i:
  - KA-A3 re-run 143 s;
  - 9.4 E3 x 4: 2,135 s;
  - 9.0 R0 / R2 / E3 x 4: 2,677 s.
  - No job was stopped, and the 7,200 s cap was not reached.
- **CPU, minutes:** rows 1 s, KA tables 7 s, graders about 1-2 min each.
- **Total:** about 3.5 h (B 2.1 h CPU-heavy + A 1.4 h GPU). runs/ 87 MB; parts_b/ 3.9 MB. Free disk 296 GB throughout;
  swap below 0.7 GB.

## 8. Files (all in this folder)

- **Criteria:** FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, SCRIPTS_SHA256.txt.
- **Part A:**
  - esw1_rows.py -> esw1_rows.json / .out;
  - esw1_gradeA.py -> esw1_gradeA.json / .out (lane words);
  - esw1_drive.py;
  - cla4_nbody.py, cla4_kernel.py, cla4_setup.json (byte-identical copies);
  - runs/ (16 new runs, plus runs/rerun_KA_A3/).
- **Part B:**
  - esw1_lib.py, esw1b_run.py, run_b.sh;
  - esw1_ka_tables.py -> esw1_ka_tables.json / .out;
  - smoke_check.py -> smoke/smoke_check.json;
  - esw1b_grade.py -> esw1b_grade.json / .out, esw1b_grade_MUTATE.json / .out;
  - parts_b/, smoke/, run.done, run_b_a.done.
- **Logs:** logs/ (run_b_a.log, smoke.*, ka_tables.*, grade_b.*, gradeA*.log, nbody.log, drive_A.out, spent_A.json,
  status_A.txt, epoch stamps).

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
