# DR4PG5 frozen criteria: does the slight-boost template's planted-sky bias keep falling with more node skies?

Written and committed alone, before any script, table or fit of this lane. POST HOC (the data velocities were seen by
DR4PG1). Stage 1 uses mock skies only; no data velocity is read in stage 1. The registered Gaia DR4 wide-binary label
stays UNDECIDED on both footings whatever this lane reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
and P9 stay ADOPTED. Adopts nothing.

Why: DR4PG4's stage B (result 3e49f0d896; coordinator erratum ERRATUM_2026-12-06.md) measured the TP6c planted-sky bias
at K = 1,024 / 2,048 / 4,096 node skies (P_TP6c +0.716 / +0.514 / +0.362, K8f_TP6c +1.361 / +0.815 / +0.471 sigma-bar).
Its floor of about 0.2 came from the frozen 1 / K form and is not measured: whether the bias levels off is open. This lane
measures it.

## 1. Carried over unchanged (copied from DR4PG4, blob hashes recorded in the code commit)

DR4PG4's estimator exactly as it froze it: pg4_lib.py, pg4_run.py, pg4_second.py, pg4_frozen.json (tau = 0.001,
c = 0.75), and its light configuration and sky-input files (work/prep, read from DR4PG4's work and copied here). Node grid
TP6c: A = -0.75, 0, 0.75, 1.5, 2.25, 3.0. Node skies are DR4PG1's density seeds k = 0, 1, 2, ... (node A = 0 for k < 2,048
read from DR4PG1's D skies, all others drawn with `sky_cx_A`), common to every node, exactly as DR4PG4. Tables by DR4PG1's
smooth_tables. Fit: LC, as DR4PG4. Bias b = (mean A-hat - truth) / sigma-bar, sigma-bar = mean reported sigma_A of the
2,048-sky fit of the same family (DR4PG4's unit), on the same planted skies: P_TP6c 0-99 (DR4PG2) and K8f_TP6c 0-99
(DR4PG3; truth 2.226).

## 2. Stage 1 (runs without a pass)

**Known answer first.** From the copied code: the 4,096-sky TP6c table built here equals DR4PG4's TP6c_K4096_NA bit for
bit, and the 2,048-sky table equals DR4PG3's; refitting with the 1,024 / 2,048 / 4,096 tables reproduces DR4PG4's biases
(+0.716 / +0.514 / +0.362; +1.361 / +0.815 / +0.471, to the printed digits). **Mutation twin (must fail):** the 4,096
table with nodes A = 0.75 and A = 1.5 swapped differs from DR4PG4's and moves the bias on P_TP6c 0-9 by more than 1e-6.

**Ladder.** Tables from the first K node skies, K = 4,096, 8,192, 16,384, 32,768, 65,536 (nested, as DR4PG4); bias on both
families at each K.

**Realisation scatter of b at fixed K.** Four DISJOINT 4,096-sky blocks (skies 0-4,095, 4,096-8,191, 8,192-12,287,
12,288-16,383) each give a table and a bias; s(4,096) = sample SD of the four (per family). Scaled to other K as
s(K) = s(4,096) sqrt(4,096 / K) (independent sampling noise). Checked, budget allowing, with four disjoint 16,384-sky
blocks (skies 0-16,383, ..., 49,152-65,535): if the measured s(16,384) lies within a factor 2 of the scaled value the
scaling stands; otherwise s(K) for K >= 16,384 is the measured s(16,384) sqrt(16,384 / K).

**Forms fitted (all three reported with parameters and rms residual, through K = 1,024 ... 65,536, weighted by 1 / s(K)^2;
none preferred in advance):** b_inf + c / K; b_inf + c / sqrt(K); a K^-p (no floor).

**Words, per family, from the ladder and s(K):**
- **FALLS THROUGH THE MARK:** |b(65,536)| <= 0.1 + s(65,536).
- **LEVELS OFF:** not the above, and both of the last two doublings change b by less than the block scatter
  (|b(16,384) - b(32,768)| < s(16,384) and |b(32,768) - b(65,536)| < s(32,768)).
- **STILL FALLING, MARK NOT REACHED:** not the above, and the last doubling lowers |b| by at least s(32,768).
- **NO WORD:** anything else.

**Stage word:** FALLS THROUGH THE MARK if both families read it; LEVELS OFF if either reads LEVELS OFF; STILL FALLING, MARK
NOT REACHED if either reads it and neither levels off; otherwise NO WORD. If the ladder stops short of 65,536 on compute
(a compute departure committed before), the same rules apply with the largest finished K in place of 65,536.

The sampling error of the mean over the 100 planted skies (about 0.1 sigma-bar) is common to every K on the same skies; it
is printed beside every b and is not part of the word.

**Information, budget allowing after the graded ladder:** BLc's Newton-sky lines K2 (coverage) and K3 (SD / bound) with BLc
node tables at 16,384 skies, on DR4PG4's fresh NR skies.

## 3. Stage 2 (only if stage 1 reads FALLS THROUGH THE MARK on both families; the coordinating session is messaged first)

K* = the smallest ladder K at which |b(K)| <= 0.1 + s(K) on both families. TP6c and TP6a node tables are built at K*, and
DR4PG4's full calibration (pg4_cal: K1-K8, twins with bites, second path, forecast; marks unchanged) runs on DR4PG4's fresh
grading skies plus the TP6 families drawn by DR4PG4's sky stage with DR4PG4's seeds. A data run only for a cell whose every
line passes, exactly as DR4PG4 froze it (pg4_data, one loader extraction after the calibration is committed, one run per
cell). Otherwise NO WORD.

## 4. Machine

At most 6 processes, each <= 1.5 GB resident (node-sky histograms accumulated in 4,096-sky groups, combined into
16,384-sky sets and deleted as they finish; tables built one or two at a time and deleted after their fits); nice 17.
Before every dispatch: memory free >= 40 % for 6 processes, 30-40 % for 2, below 30 % wait; swap not rising by more than
256 MB between checks; free disk >= 156 GB decimal. `work/` under 6 GB. Wall budget 5 hours from the first new table; if
65,536 does not fit, the ladder stops at the largest finished K by a compute departure.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
