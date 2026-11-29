# ESW1 FROZEN CRITERIA: the early switch (k = 1, the fold) for the clock's count-switched stiffness (2026-11-23)

Written before any script of this lane exists and before any number of this lane is computed. Never edited after hashing
(`FROZEN_SHA256.txt`); changes go in `AMENDMENTS.md`, dated, marked BEFORE or POST HOC relative to the graded numbers.
Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed, pushed or downloaded; no existing file
outside this folder edited (other lanes' scripts are copied here and only the copies change; their runs, parts and grade
files are read only). Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 m/s^2 and alt a0 = 1.1312e-10 m/s^2, graded separately, never pooled. kappa = 1/2 and the share are FITTED.
Not blind: CLA2, CLA3, CLA4, HYF1, JNC1, CPF1, CSK1, MBS1 (route table), RRG1 and XJ1's RESULT / grade files were read
in full or in the parts named below before this freeze.

## 0. Step 0: is k = 1 already closed on the record? (read before freezing; no new number)

- **Forest at the fold.** Graded only under XJ1's EXACT junction (`closure_2026_11_14/XJ1_.../RESULT.md` line 47,
  `xj1b_grade.json` case E1: canonical D 3.938 (SE 0.263) NO VERDICT, alt 5.366 (0.390) FAILS) and on SLR1's sheet in
  CSK1 (`CSK1_caustic_count_key/RESULT.md` "Reported beside: k = 1 FAILS AT H7 / H9", f = 1.000 against the sheet's
  constant-f edges built on FZS1's rescaled junction, which JNC1 says the action excludes for a standing interior).
  **The hybrid junction H at k = 1 has never been graded.** Not closed.
- **Dwarf delivery at k = 1.** CLA1-CLA4 grade k = 2, 3 only (RRG1's rows exist for k 2, 3 only). Not graded.
- **CPF1.** Its bound N(< R_fold) <= Q_ta <= 1.727 M_b holds at R_fold for the clock's own charge in the law-dominated
  regime, so the clock's (b2) count switch at k = 1 FAILS AT T* there by the same numbers (C_law grows with R). That
  covers the law-dominated reading only. The CLA lanes model delivery as CMB-cold dust (MBS1 route A: "the clock falls as
  CMB-cold dust before the fold ... needs the count switch"), which CPF1 lists as an exit it does not close. ESW1 asks the
  route-A question at k = 1. Not closed in that reading.
- Lane therefore runs. If a grader of this lane finds that a reading is identical to a stored record value, it says so.

**Hand estimate (before any number).** RRG1's NFW reference falls with radius (9.4, z 0: s_2 0.80, s_3 0.84), and
R_1 / R_2 is about 1.47, so the reference at R_1 is about 0.75; CLA4's finest-rung dwarf D_2 is 0.73-0.80 (canonical).
Guess: D_1 at 9.4 below 0.794 at E3 (70 %), so DWARFS SHORT (70 %). The hybrid draws from R_fold to R_zv; at k = 2, 3
it cut the exact junction's D by 7-8x, and E1 is 3.9 / 5.4, so H1 about 0.5-1.3: HOLDS on both footings (85 %).
Expected lane word: FOREST HOLDS BUT DWARFS SHORT (60 %); BOTH FAIL (10 %); EARLY SWITCH WORKS (10 %); NOT RESOLVED (20 %).

## 1. Part A: dwarf delivery at k = 1 (clumpy hierarchical assembly)

### 1.1 Rows at k = 1 (`esw1_rows.py` -> `esw1_rows.json/.out`)
RRG1's budget code copied (SRH1 prefix executed read-only; XJ1 shell runs read-only), with k = 1 added:
R_1 = XJ1's reader at FLD1 column 2 (R_fold); demand_1 = min(X(x_1), X_s) (RRG1's CB, unscaled); C_R(<R_1) and
s_1 = C_R / demand reported (NFW reference). Same grid (log M_b 8.0 ... 11.5), z 0 and 0.3, both footings.
Reported: column 5 (R_1 of XJ1's shell runs) against column 2, max relative deviation.

### 1.2 D_1 per run (`esw1_gradeA.py`)
CLA4's `analyse` copied: every run graded at its own mass (r_ta from the run's own rho_ta, log M_b = log((1 - f_b) M_ta
/ X_s)); R_k and demand interpolated in log M_b as CLA4 (log R linear, demand linear). D_k = X_s F(< R_k) / demand_k,
F = C(< R_k) / C(< r_ta) (particles only). f_k = mass fraction inside R_k with pericentre count >= k (reported, no gate).
k = 1, 2, 3 all computed; k = 1 graded.

### 1.3 Runs
- **Graded set (CLA4's exact MLX kernel, fixed frequency map):** `runs/` of CLA4 read only, plus new runs made in this
  folder with byte-identical copies of `cla4_nbody.py`, `cla4_kernel.py` and `cla4_setup.json` (only the output folder,
  which is the script's own folder, differs). Configs are CLA4's: R0 (N_g 44, eps_c, modes 44), R2 (58, eps_c / 2.25,
  modes 58, fix), N2b (92, eps_c / 2.25, modes 58, fix), E3 (66, eps_c / 3.375, modes 58, fix).
  - log M_b 9.4 (input 9.224): seeds 0, 8, 16, 19, 21, 23 (CLA4's). Existing: R0, R2, N2b all six; E3 seeds 0, 8.
    **New: E3 for seeds 16, 19, 21, 23.**
  - log M_b 9.0 (input 8.824): **new R0, R2, E3 for seeds 1, 3, 6, 8** = the first four CLA3 9.0 draws in draw order
    with |log M_b(z 0) - 9.0| <= 0.15 in CLA3's run (CLA3 draws 1, 3, 6, 8, 12 qualify).
- **Flagged sets (reported only, never graded):** CLA3's 9.4 and 9.0 runs (old torch kernel with 0.2-0.8 % force errors;
  its rung 2 has the frequency-map defect), and CLA2's 9.4 runs (old kernel, different draws).
- **10.45 check:** CLA2's three gate-passing 10.45 runs (draws 10, 13, 17; old kernel, rung 0) regraded at k = 1.

### 1.4 Statistics per footing, dwarf mass T in {9.4, 9.0}, z in {0, 0.3} (four cells per footing)
- Finest rung = E3; previous rung = R2. Use the seeds with both E3 and R2 (need >= 6 at 9.4, >= 4 at 9.0; else the cell
  is NOT RESOLVED (TOO FEW SEEDS)).
- Dmed = median over seeds of D_1(E3) at own mass. Dcor = median over seeds of D_1(E3) x 10^(-0.58 (log M_b,own - T))
  (mass-corrected to T with the fixed slope 0.58, the middle of CLA2's within-group +0.44 to +0.73).
- Trend s = mean over seeds of [log10 D_1(E3) - log10 D_1(R2)].
- **Cell DELIVERED**: both Dmed and Dcor in [0.794, 1.26], and both x 10^min(s, 0) >= 0.794 (one more step of the
  measured size, if falling, does not take it below the band).
- **Cell SHORT**: Dmed < 0.794 and Dmed x 10^max(s, 0) < 0.794 (one more step of the measured size, if rising, does not
  bring it into the band).
- **Cell OVERSUPPLIED**: Dmed > 1.26 and Dcor > 1.26.
- Otherwise **NOT RESOLVED**.
- Reported beside (no word): R0 -> R2 step, N2b (9.4: N x 4 at R2's softening), each run's D_1 / D_2 / D_3 and f_1.

### 1.5 The 10.45 check
Median over CLA2's three gate-passing 10.45 runs of D_1 at own mass, z 0 and z 0.3 (per footing):
**NORMAL OVERSUPPLIED** if the median exceeds 1.26 at either z; **NORMAL IN BAND** if in [0.794, 1.26] at both;
**NORMAL SHORT** otherwise (reported; it does not fail A by itself, since CLA2's 10.45 runs are rung 0 old kernel).

### 1.6 A-word per footing
- **DWARFS DELIVERED**: all four cells DELIVERED and the 10.45 check is not NORMAL OVERSUPPLIED.
- **DWARFS SHORT**: any cell SHORT.
- **OVERSUPPLIED**: no cell SHORT, and some cell OVERSUPPLIED or the 10.45 check NORMAL OVERSUPPLIED.
- **NOT RESOLVED**: otherwise.
A passes iff DWARFS DELIVERED; A fails iff DWARFS SHORT or OVERSUPPLIED.

### 1.7 Known answers (A)
- **KA-A1** rows: this lane's k = 2, 3 rows equal `rrg1_budget.json` rows (R_k_kpc, demand) to 1e-12 relative.
- **KA-A2** (k = 3 / k = 2 in place of k = 1 reproduces CLA4): this lane's analyse at k = 2, 3 on CLA4's runs equals
  `cla4_grade.json` "runs" D values to 1e-9 relative (every run, both z, both footings).
- **KA-A3** (code copy reproduces CLA4's run): a re-run of CLA4's H 9.4 seed 0 R0 with the copied code gives D_2, D_3
  (z 0, 0.3, both footings) within 0.005 dex of CLA4's file (GPU float32 summation order may differ; bitwise not required).
- **KA-A4** setup copy byte-identical (sha256) to CLA4's `cla4_setup.json`; nbody and kernel copies byte-identical.

### 1.8 MUTATE (A)
- **MU-A1 (supply x 2.5)**: every D_1 multiplied by 2.5 (10.45 too). Applicable if the A word is DWARFS SHORT or NOT
  RESOLVED; bites if the A word changes.
- **MU-A2 (S in place of H)**: the 9.4 cells' E3 values replaced by CLA4's smooth control S at R2 (seed 0; the S value for
  every seed, trend 0). Applicable if the A word is DWARFS DELIVERED or OVERSUPPLIED; bites if the word changes.

## 2. Part B: the hybrid junction at caustic 1 on the Lyman-alpha forest

### 2.1 Build
HYF1's build B copied (hyf1_lib.py -> esw1_lib.py, hyf1b_run.py -> esw1b_run.py, run_b.sh -> run_b.sh, hyf1b_grade.py ->
esw1b_grade.py, hyf1_ka_tables.py -> esw1_ka_tables.py) with only these changes:
- **H1** = JNC1's hybrid H with R_k = R_fold = XJ1's reader at FLD1 column 2 (`XL.COL_FOLD`), the draw between R_fold and
  R_zv (column 3, capped at r_ta); same rule for R_h, t_h, regime L, v*(z), above-v* reference rows. No factor on the law.
- **Ec1 (control)** = XJ1's exact junction at the fold, built through `xj1_lib2.exact_fn(ft, z, vst, COL_FOLD, 1.0)` (XJ1's
  kind "E", f = 1). It must reproduce XJ1's stored E1.
- Fields per part: R, H1, Ec1 (and TWB = R + 2 (H1 - R) at the anchors). Box, realisation, gas, flux, seeds 0-3 in all 12
  bins, brackets (anchors, seeds 0 and 1), estimator, D, SE, gate 4, labels and FRAGILE rule are HYF1's unchanged.
- One runner, nice -n 19, under caffeinate -i, one part per process, resumable, HYF1's memory / disk / swap guards.
  Nothing else of this lane runs during part B.

### 2.2 Known answers (B) (all must pass before a HOLDS can be read)
- **KA-H (k = 1)**: HYF1's items (a)-(f) on every halo, all 12 forest redshifts, both footings, at k = 1; item (e): H1 with
  R_h forced to r_ta equals `exact_fn(COL_FOLD, 1.0)` node by node to 1e-12.
- **KA-JNC**: HYF1's KA-JNC (JNC1's k 2, 3 items as printed and the totals) reproduced by the copied library.
- **KA-K3 (k = 3 in place of k = 1 reproduces HYF1)**: in the smoke part (prim z 2.2 seed 0), an extra field H3 built by
  the copied library equals HYF1's `parts_b/prim_z2.2_s0_<ft>.json` H3 flux power to 1e-9 relative at every k_v > 0, and
  R equals it too. Smoke only; H3 is not built in the production parts.
- **KA-CTRL**: Ec1's graded D and SE equal XJ1's stored E1 (`xj1b_grade.json`: canonical 3.937776247308877 /
  0.2629219046662042; alt 5.366455246598798 / 0.38982887305717245) to 1e-9 relative, and every primary part's R and Ec1
  flux power equals XJ1's first-pass `parts_b` file (R, E1) to 1e-9 relative at every k_v > 0.
- KA-R, KA-5, KA-C, KA-INF, KA-N, KA-F, KA-M, KA-K and the seed test KA-S as HYF1's grader, unchanged in rule.

### 2.3 Twins (B)
- TW-A (read from FWN1R) and TW-B (R + 2 (H1 - R) at the anchors, bites if the anchor statistic grows by >= 2.5x) as HYF1.
- **MU (MUTATE)**: H1 with the draw taken to r_ta = XJ1's exact junction E1 (graded through Ec1 when KA-H (e) passes).
  Bites if |D(H1) / D(Ec1) - 1| > 0.01 on that footing.

### 2.4 B-word per footing
H1's label by HYF1's rule: FOREST ROW HOLDS AT FLUX LEVEL (all known answers pass, TW-A and TW-B bite, KA-S, KA-M,
D + 2 SE < 4); FAILS (D - 2 SE > 4); else NO VERDICT; ", FRAGILE (...)" if a frozen bracket's 12-bin estimate crosses 4.
B holds iff HOLDS (FRAGILE carried); B fails iff FAILS; else B unresolved.

## 3. Lane words (per footing; precedence top to bottom)
1. **NO VERDICT**: any of KA-A1, KA-A2, KA-A4 fails, KA-A3 fails, a B known answer fails, or an applicable MUTATE twin
   (MU-A1 / MU-A2 for A; MU for B) does not bite.
2. **EARLY SWITCH WORKS**: A passes and B holds.
3. **DWARFS DELIVERED BUT FOREST BROKEN**: A passes and B fails.
4. **FOREST HOLDS BUT DWARFS SHORT**: A fails and B holds (if A failed by OVERSUPPLIED, the word carries "(A: OVERSUPPLIED)").
5. **BOTH FAIL**: A fails and B fails.
6. **NOT RESOLVED**: anything else (the resolved half is stated).

## 4. Compute (one heavy job at a time)
Order: (i) rows and the A regrade of existing runs (CPU, minutes); (ii) B smoke part, then B's 96 parts (CPU, about 2-2.5 h,
peak about 9.4 GB), alone; (iii) new A runs, one GPU job at a time, nice -n 19 under caffeinate -i, resumable (CLA4's
checkpointing): KA-A3 re-run first, then 9.4 E3 seeds 16, 19, 21, 23, then 9.0 seed-major R0, R2, E3 for seeds 1, 3, 6, 8.
No new A job starts once this lane's A-run wall exceeds 7,200 s (cells left short of seeds read NOT RESOLVED (TOO FEW
SEEDS)). No 1024^3 run. Waits poll a PID or status file, never `pgrep -f`. Free disk and memory checked before each stage.

## 5. Output
`RESULT.md` (lane word first; step-0 record check; D_1 table per mass / z / footing with resolution trend; 10.45 check; H1
D (SE), D + 2 SE per footing with brackets and control; MUTATE; known answers; amendments; criteria sha256; compute tally
from all stage logs; files). It ends "Adopts nothing. kappa = 1/2 FITTED; not theory closed."
