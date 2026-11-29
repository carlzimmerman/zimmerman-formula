# EFD1 RESULT: earlier dwarf formation (a small-scale boost of the linear spectrum) against dwarf delivery and the forest (2026-11-23)

Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed, pushed or downloaded; no existing
file edited (CLA4's, HYF1's scripts copied here; other lanes' runs, parts and grade files read only). Criteria
`FROZEN_CRITERIA.md`, sha256 12c38af0d3422ec7926715cf9dd78a25f17115f85c1bb0177e2270aa9f5c5702, frozen 2026-11-23T12:00:55Z,
before any number of this lane. Amendments (`AMENDMENTS.md`): A1 before any graded number (forest-build validity); A2
POST HOC (A2 also run in part A, reported only). Not blind (DRQ1, CLA3/CLA4, ESW1, HYF1 read; disclosed). Cold dark energy
is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 1. Lane word

| | canonical | alt |
|---|---|---|
| **lane word (frozen rules)** | **NO VERDICT** (part-B known answer KA-M fails); behind it **BOTH FAIL** | **NO VERDICT** (KA-M); behind it **BOTH FAIL** |
| part A at A3 (frozen) | DWARFS DELIVERED, but GIANTS OVERSUPPLIED (10.45: 1.53 / 1.90 at z 0) -> does not deliver | same (1.38 / 1.72) |
| part A at A2 (POST HOC) | DWARFS DELIVERED, GIANTS OVERSUPPLIED (1.36-1.57) | DWARFS BORDERLINE, GIANTS OVERSUPPLIED (1.24-1.42) |
| forest | A3 not evaluable in the halo-model build (A1); at A2 **FOREST BROKEN**: D ~ 26,000 vs gate 4 | same |
| MUTATE | MU-A0 bites; MU-B bites; TW-A / TW-B bite; MU-G not applicable (base already oversupplied; twin reads oversupplied 2.1-3.5) | same |

**Plainly.** No boost in this family does the job.
- **The boost delivers the dwarfs, but it is not selective.** A3 (P x 12.6 above k_b = 3.5 / Mpc) lifts the dwarf charge
  by 1.85-3.6x. Every dwarf cell clears 0.794, at 1.09-1.84. But the same boost lifts the 10.45 giants' charge by up to
  1.6x (one draw), even though sigma at their Lagrangian radius moves only 1.9 %. Earlier-forming substructure concentrates
  every halo, not only dwarfs. A2 (P x 4.5) does the same at a smaller size: dwarfs 0.85-1.06 canonical, giants 1.36-1.57.
- **The forest rules it out by orders of magnitude.** At A2 the boosted spectrum moves the forest by Delta chi^2 ~ 26,000
  (gate 4). That is the boost alone: RB (reference layout, boosted) gives 25,946, the hybrid adds under 0.5 %. Even the
  cleanest bin, z 4.4 (where KA-M passes), gives 168 by itself. At A3 the halo model puts more than all the matter into
  haloes at z 2.2, so the build cannot be evaluated there.
- **What the forest allows does nothing for dwarfs.** Linear response gives A_allow ~ 0.04 (sigma at 9.0 / 9.4 up 0.15 /
  0.07 %). The single cleanest bin alone would allow A <= 0.54 at most (sigma up 2.0 / 0.9 %). DRQ1 needs q 1.09-3.55 in
  concentration; the boost that delivered needed sigma(9.0) x 1.13-1.37. The forest allows about 1 % of that.
- **Why NO VERDICT.** KA-M (realised 3D power against the halo-model expectation) fails at z 2.2 and 3.0. There, at A2,
  the boosted lognormal smooth component (normalised by 1 / fs_exp^2, fs_exp 0.16 at z 2.2) runs away to 13-130x the
  expected power. The frozen precedence makes any failing known answer NO VERDICT. The z 4.4 bin, where KA-M passes, is
  still ~40x over the gate. So the substance behind the word does not depend on the failing bins.

**NO-GO reading (DRQ1 / G3C1).** Route (c), earlier dwarf formation through a small-scale boost of the primordial
spectrum, fails. Any boost large enough to deliver the dwarfs also oversupplies the giants and breaks the Lyman-alpha
forest by a factor of thousands. The forest-allowed boost changes dwarf sigma by under 1-2 %. With this route closed,
form B's dust-delivered halo is refuted at log M_b <= 9.4 on both footings unless the two remaining paper routes deliver:
the energy sink at the k-th crossing, or post-switch transport from the shell.

## 2. Boost family and sigma ratios (`efd1_design.out`)

B(k) = 1 + A y^4 / (1 + y^4), y = k / k_b, on the linear P at every z. A = q^2 - 1 for DRQ1's q 1.09 / 2.12 / 3.55. k_b is
the smallest k_b with sigma(R_L(10.45)) up <= 2 % at A3: **k_b = 3.5075 / Mpc**. R_L = 0.751 / 1.021 / 2.286 Mpc for
9.0 / 9.4 / 10.45. KA-D passes.

| | A | sigma ratio 9.0 / 9.4 / 10.45 (CLASS) | sigma_8 ratio | B - 1 at 0.2 / Mpc | EH (forest) 9.0 / 9.4 / 10.45 | forest build (fs_exp min, A1) |
|---|---|---|---|---|---|---|
| A1 | 0.1881 | 1.0072 / 1.0033 / 1.0003 | 1.00000 | 2.0e-6 | 1.0072 / 1.0033 / 1.0003 | 0.411 valid |
| A2 | 3.4944 | 1.1259 / 1.0601 / 1.0059 | 1.00006 | 3.7e-5 | 1.1257 / 1.0598 / 1.0058 | 0.156 valid |
| A3 | 11.6025 | 1.3743 / 1.1878 / 1.0194 | 1.00018 | 1.2e-4 | 1.3739 / 1.1871 / 1.0192 | -0.063 NOT VALID |
| MU-G (f = 1, A3) | 11.6025 | 3.55 everywhere | 3.55 | 11.6 | | |

The CMB is untouched (B - 1 <= 1.2e-4 at 0.2 / Mpc). On the forest model's mass grid (`efd1b_valid.out`), sigma rises by
1.75 / 1.30 / 1.07 (A2) and 2.81 / 1.81 / 1.22 (A3) at 1e8 / 1e10 / 1e11 Msun/h. Frontier (reported only): with the
10.45 rule, the most sigma(9.4) can rise over k_b in [0.1, 100] is 1.228, and only with A ~ 1e6 at k_b 89.

## 3. Part A: D per mass / z / k / amplitude / footing (`efd1_gradeA.out`)

D_ext = DRQ1's spec D_ext x rho_A (paired R2 ratio over seeds 0, 8, 19 at 9.4 and draws 1, 3, 6 at 9.0, corrected to
the control's mass with beta_0) x rho_E3 (R2 -> E3 step at 9.4 seed 0, boosted against A = 0). Bound: one-sided 95 %.

| footing | cell | spec D_ext (A = 0) | A3: rho_A (SE) / rho_E3 / **D_ext** [lo, up] | A2 (POST HOC): rho_A / rho_E3 / **D_ext** [lo, up] |
|---|---|---|---|---|
| canonical | 9.4 z0 k2 | 0.721 | 1.853 (0.110) / 0.957 / **1.278** [1.05, 1.55] | 1.352 / 1.050 / **1.023** [0.78, 1.34] |
| canonical | 9.4 z0 k3 | 0.698 | 2.214 / 0.940 / **1.451** | 1.519 / 0.980 / **1.038** |
| canonical | 9.4 z0.3 k2 | 0.601 | 1.951 / 1.023 / **1.199** | 1.393 / 1.209 / **1.012** |
| canonical | 9.4 z0.3 k3 | 0.569 | 2.380 / 0.989 / **1.339** | 1.537 / 1.128 / **0.986** |
| canonical | 9.0 z0 k2 | 0.550 | 2.333 / 0.957 / **1.229** | 1.556 / 1.050 / **0.899** |
| canonical | 9.0 z0 k3 | 0.539 | 2.639 / 0.940 / **1.337** | 1.606 / 0.980 / **0.848** |
| canonical | 9.0 z0.3 k2 | 0.520 | 2.919 / 1.023 / **1.553** | 1.662 / 1.209 / **1.046** |
| canonical | 9.0 z0.3 k3 | 0.520 | 3.569 / 0.989 / **1.837** | 1.800 / 1.128 / **1.056** |
| alt | 9.4 z0 k2 / k3 | 0.654 / 0.633 | **1.160 / 1.317** | **0.928 / 0.941** |
| alt | 9.4 z0.3 k2 / k3 | 0.545 / 0.516 | **1.088 / 1.214** | **0.918 / 0.893** |
| alt | 9.0 z0 k2 / k3 | 0.500 / 0.489 | **1.116 / 1.213** | **0.816 / 0.769 (BORDERLINE)** |
| alt | 9.0 z0.3 k2 / k3 | 0.472 / 0.472 | **1.409 / 1.665** | **0.949 / 0.957** |

- **Controls.** A = 0 pairs are CLA4's R2 / E3 files and ESW1's 9.0 R2 files. KA-0 re-ran CLA4 9.4 seed 0 R2 with the copied
  code and matched it to relative 0.
- **Resolution check (9.4 seed 0).** rho_E3 at A3 is 0.94-1.02. At z 0 the boosted run's own R2 -> E3 step is about -13 %
  (k 2) and -16 % (k 3), against -9 / -11 % at A = 0 (CLA4 seed 0). So finer softening still lowers D, slightly faster
  with the boost. At A2 rho_E3 is 0.98-1.21, and at z 0.3 the step goes up. This is one seed, carried as its own
  uncertainty.
- **Per seed (canonical 9.4 z0 k2).** A3 gives 1.225 / 1.462 / 1.069 against A = 0's 0.656 / 0.702 / 0.816. D at R_k / 2
  rises 2.1-3.9x. Crossed fractions stay 0.85-1.00.
- **Direct (unpaired) geometric means at R2.** A3: 9.4 1.24-1.49, 9.0 1.02-1.41 canonical. A2: 9.4 0.95-1.00, 9.0
  0.70-0.74 canonical.
- **Caveat, disclosed in A2.** The boosted 9.0 runs end 0.5-0.8 dex below their controls' own mass (log M_b 8.25-8.59
  against 9.04-9.11). The central object is a smaller, earlier-formed clump. The frozen beta_0 correction moves them back
  over that span, which is an extrapolation. The 9.4 runs move 0.0-0.4 dex.
- **The boosted dwarfs overshoot.** At A3 they reach D 1.1-1.8, past the 1.26 band edge that applies to giants.

**10.45 check** (draw 7 at R2; D_gen = DRQ1's CLA2 fit, flagged old kernel; one draw):

| footing | z0 k2 | z0 k3 | z0.3 k2 | z0.3 k3 | raw R2 D(A) / D(0), z0 k2 |
|---|---|---|---|---|---|
| canonical A3 | 1.526 | 1.896 | 1.175 | 1.461 | 1.299 / 0.991 |
| canonical A2 | 1.364 | 1.529 | 1.455 | 1.565 | 1.162 / 0.991 |
| alt A3 | 1.384 | 1.717 | 1.065 | 1.325 | 1.178 / 0.898 |
| alt A2 | 1.237 | 1.385 | 1.319 | 1.417 | 1.053 / 0.898 |

The giants' charge rises 17-61 % while their sigma moves 0.6-1.9 %. A3 at z 0.3 has an own-mass jump (10.06 against
10.44). The giants word rests on one draw: the paired ratio is robust to its mass, but not to draw-to-draw scatter.

## 4. Part B: the forest at A2 (A3 not evaluable; A1), gate 4, flux level, 4 seeds x 12 bins (`efd1b_grade.out`)

| case | canonical D (SE); D + 2 SE | alt D (SE); D + 2 SE | label |
|---|---|---|---|
| **HB2** (hybrid k 2, boosted) | 26,064 (2,010); 30,088 | 26,055 (2,010); 30,080 | FOREST ROW FAILS AT FLUX LEVEL |
| **HB3** (hybrid k 3, boosted) | 26,013 (2,010); 30,029 | 26,004 (2,010); 30,022 | FOREST ROW FAILS AT FLUX LEVEL |
| RB (reference, boosted; the boost alone) | 25,946 (2,000) | 25,940 (2,000) | FAILS |
| control: HYF1 H2 / H3 at A = 0 (stored) | 0.176 (0.033) / 0.063 (0.014) | 0.222 (0.031) / 0.075 (0.011) | HOLDS |

- **Per bin (HB3 canonical), z 2.2 -> 4.4:** 1,330, 2,450, 2,610, 1,580, 2,910, 2,420, 2,730, 1,010, 721, 438, 236, 168.
- **Flux-power ratio at k_v 0.03 s/km:** 1.54 (z 2.2) to 1.76 (z 4.0).
- **Brackets.** All six frozen brackets and the measured smoothing range stay at 2.3-3.2e4. Not fragile; FAILS throughout.
- **Forest-allowed boost (linear response, reported).** A_allow = 3.4944 sqrt(4 / (D + 2 SE)) = 0.0403 (RB, HB2, HB3, both
  footings). That raises sigma at 9.0 / 9.4 / 10.45 by 1.0015 / 1.0007 / 1.0001. A generous bound from z 4.4 alone:
  A <= 0.54, sigma(9.0) x 1.020, sigma(9.4) x 1.009.
- **Forest word.** FOREST BROKEN at A2. At A3 (chosen by section 3, beyond the build) it reads "FOREST BROKEN (measured
  at A2; A3 lies beyond the build)" under A1, which assumes the forest change grows with A.

## 5. MUTATE and known answers

| check | result |
|---|---|
| KA-A1 kernel / setup byte-identical; KA-A2 efd1_nbody.py with the boost edits undone = cla4_nbody.py byte for byte | PASS |
| KA-0 (A = 0 replay of CLA4 9.4 s0 R2) | PASS, relative 0 |
| KA-A0 (rho = 1 returns DRQ1's D_ext / D_gen exactly); KA-D; KA-PRE (copied pre-screen reproduces CLA3's 9.0 draws 0-12) | PASS |
| KA-B0 (A = 0 smoke part: R, RB, HB2, HB3, TWB flux = HYF1's R, R, H2, H3, TWB) | PASS, relative 0 on both footings |
| KA-R, KA-CTRL (R flux = XJ1 / HYF1 parts, 48 files), KA-5, KA-C, KA-INF, KA-N, KA-F, KA-H, KA-JNC, KA-K, seed test | PASS |
| **KA-M** (realised 3D power ratio against the tables' expectation) | **FAIL**: z 2.2 realised 13.5 / 60 / 132 vs expected 1.04 / 1.14 / 1.24 at k 1 / 3 / 5 h/Mpc; z 3.0 k 1 0.96 vs 1.05; passes at z 4.4. The boosted lognormal at low fs_exp runs away -> lane NO VERDICT |
| MU-A0 (A3, and A2 canonical: rho x 0) | DELIVERED -> SHORT: bites |
| MU-A1 | not applicable (no amplitude SHORT) |
| MU-G (boost at all k, A3, 10.45) | 2.14-3.54 canonical (1.94-3.21 alt), reads OVERSUPPLIED. Not applicable as a bite, since A3's giants are already oversupplied; it shows the check can see oversupply |
| MU-B (labels FAIL -> HYF1's stored A = 0 must HOLD) | HOLDS: bites; TW-A (1.50 / 1.26) and TW-B (x 2.68) bite |
| Lean | EFD1.lean (E1-E6: giants 1.163 x 1.3123 > 1.26; A2 giants; dwarfs 0.601 x 1.9508 x 1.0228 >= 0.794; forest 26013 - 2 x 2010 > 4; A_allow < 0.0404; control < 4) compiles, exit 0 (`compile.txt`). EFD1_MUTATE.lean (giants <= 1.26) fails, exit 1 (`compile_MUTATE.txt`). Arithmetic only |

## 6. Amendments

- **A1 (before any graded number).** The forest build is valid only if fs_exp >= 0.10 at all 12 z. A3 is not valid
  (-0.063 at z 2.2), so B runs at A2. Seen in a 96^3 debug part and a tables check, scratchpad only.
- **A2 (POST HOC).** A2 was also run in part A. The frozen stop rule assumed a failure at A3 meant failure below it, but a
  giants oversupply shrinks with A. A2 is reported only, and the frozen word comes from A3.
- **Code edits after A3's numbers (disclosed).** efd1_gradeA.py was changed in two places: MU-G is marked not applicable
  when the base is already oversupplied, and MU-A0 is computed per footing. efd1_words.py gained the frozen / post hoc
  split and the part-B known answers. SCRIPTS_SHA256.txt was hashed before the first production part.
- **Debug runs (disclosed).** The part-B 96^3 debug build (A3 one part, A2 48 parts) and its grade ran in the scratchpad
  only. I saw RB per-bin values of order 1e3 there before the production run.

## 7. Compute (logs/spent_A.json, logs/nbody.log, logs/run_b_a.log, epoch stamps)

- **Part A (GPU, one job at a time, nice 19, caffeinate -i): 19 jobs, 7,346 s (2.04 h).**
  - KA-0 160 s; 10.45 control 182 s.
  - A3: 3,359 s. That is 9.4 R2 467 + 956 + 331, 9.0 R2 246 + 248 + 212, 10.45 233, E3 864.
  - MU-G 1,334 s.
  - A2 (post hoc): 2,113 s.
  - Budget 9,000 s not reached.
- **Part B (CPU, one runner, nice 19, caffeinate -i): 96 parts, 7,943 s (2.21 h).** Peak RSS per part 10.6 GB. Smokes
  88 s (A = 0) and 94 s (A2); peak RSS 10.4 / 11.4 GB by /usr/bin/time, physical footprint 0.34 GB.
- **CPU, minutes.**
  - Design 22 s; validity tables about 3 min; fs check about 2 min.
  - 96^3 debug about 13 min; graders about 1-3 min each; Lean 28 s.
- **Total about 4.3 h.** That is over the ~4 h brief by about 0.3 h, almost all from the post hoc A2 stage.
- **Other load.** Another session's 8-worker CPU job (closure_2026_11_22 FRW1, ske1_engine.py) ran during part A and had
  finished before part B. It was not touched. Part A's wall times may be slightly inflated by it.
- **Disk.** runs/ 97 MB; parts_b/ 4.9 MB.

## 8. Files (all in this folder)

- **Criteria:** FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, SCRIPTS_SHA256.txt.
- **Design:** efd1_design.py -> .json / .out.
- **Part A:**
  - efd1_nbody.py, cla4_kernel.py, cla4_setup.json (copies);
  - efd1_drive.py, efd1_drive_posthoc.py;
  - efd1_gradeA.py -> efd1_gradeA.json / .out, efd1_gradeA_MUTATE.json / .out;
  - runs/.
- **Part B:**
  - efd1_lib.py (HYF1's lib byte for byte plus the boost and realise2), efd1b_run.py, run_b.sh;
  - efd1b_valid.py -> .json / .out;
  - smoke_check.py -> smoke/smoke_check.json, smoke_A2/;
  - efd1b_grade.py -> efd1b_grade.json / .out, efd1b_grade_MUTATE.json / .out;
  - parts_b/, run.done, run_b_a.done.
- **Words:** efd1_words.py -> efd1_words.json / .out.
- **Lean:** EFD1.lean, EFD1_MUTATE.lean, compile.txt, compile_MUTATE.txt.
- **logs/:** nbody.log, spent_A.json, status_A.txt, drive_A.out, drive_A2_posthoc.out, design.log, smoke*.log / .err,
  run_b_a.log, grade_b.log, gradeA.log, epoch stamps.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
