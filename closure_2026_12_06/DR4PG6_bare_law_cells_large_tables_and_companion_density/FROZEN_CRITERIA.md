# DR4PG6 frozen criteria: bare-law cells with large node tables and a planted density for the companion states

**POST HOC IN DESIGN:** written after DR4PG4's and DR4PG5's numbers were seen; the fixes below are chosen because those
lanes named these inputs as missing. POST HOC also with respect to the data velocities (seen by DR4PG1). Information only.
The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads. Committed alone,
before any script, sky, table or fit of this lane. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Adopts nothing.

Cells: BLc (bare law, canonical) and BLa (bare law, alt). TP6 is out of scope.

## 1. Carried over (copied from DR4PG4 / DR4PG5 byte for byte, blob hashes in the code commit)

DR4PG4's estimator (pg4_lib, pg4_run, pg4_second, pg4_cal, pg4_data; the light configuration and sky inputs), its node
grids (BL: A = -0.6, 0, 0.6, 1.2, 1.8), Catmull-Rom interpolation, the D1 taper with exact normalisation at tau = 0.001,
DR4PG2's companion weights (counts at A = 0), RUWE-bin conditioning and free f in [0, 2], the jitter-matched likelihood,
Newton fit and sandwich error, and every line, mark and twin of DR4PG4's section 7 (K1-K8, twins (a)-(d) with bites, (b)
two-sided, second-path line, forecast), and its data lines and words.

**Known answer first:** from the copied code, DR4PG4's BLc calibration (its 127 fit chunks on DR4PG4's fresh skies, c = 0.75,
2,048-sky tables) is re-run and every fitted A and sigma equals DR4PG4's fit files exactly, and its lines are reproduced
(K2 0.605, K3 1.313, K7 0.974 / -0.555, ...). Also the TC_BLa fits (DR4PG4's K7 for BLa, 0.976 / -0.602). Nothing changes
before this passes.

## 2. What changes (two fixes, nothing else)

### Fix 1: the companion states get planted densities (replaces D2's shift and the factor c)

**Prior-draw construction (used for every new table, no-companion and companion states alike).** For sky k a pair's draw
is the forward model's FIRST draw: base draws, the companion draw (`td1_lib.full_state_x`, for the companion population
only) and the mock (`pg3_lib.mock_cx_A`). The mock is exactly linear in A (the boost multiplies the wide orbit's velocity
by A b_f + 1 - A), so for each node A_k the relative proper motion is dE(A) = dE(0) + A (dE(1) - dE(0)) (same for dN),
observed through `observe`, and the draw is kept only if it passes `cut_win` and the vetoes (`fail`). Keeping the first
draws that pass is rejection sampling from the same prior as `sky_cx`'s redraw loop, so the kept draws are distributed as
`sky_cx`'s output; every node uses the same draws (common random numbers). Seeds: no-companion draws on DR4PG1's density
seeds (family D, k = 0, 1, ...); companion draws on DR4PG2's table-sky seeds (family T, central shape at f = 1.5,
k = 0, 1, ...). Check (gating): for pairs accepted at the first iteration, `sky_cx_A`'s output equals the prior-draw value
bit for bit (A = 0 and A = 1, both templates, both samples, one sky each).

**Companion densities.** Per pair, state (one star: codes 1, 2; both: code 3), RUWE bin and node: DR4PG2's construction
(histogram on the x grid, kernel h = 0.12, shrinkage m = 16 toward the pair's all-bin density of the state, unit mass
below ln 6), value channel stored (float16), x-derivatives by central differences. In A: Catmull-Rom with the D1 taper
toward the node mean and exact normalisation, as the no-companion state (tau = 0.001, masses per pair, bin and node).
Goodness of fit: the companion states' CDF is the running sum of the same interpolated density (the no-companion state
keeps its histogram CDF). The second path implements the same with its own interpolation and masses.

**Stage A (gate on fix 1; small tables).** Tables (no-companion and companion) from the first 4,096 skies of each kind;
fitted at LC on DR4PG4's fresh TC skies (60 per cell). Table noise is allowed for by two disjoint half tables (skies
0-2,047 and 2,048-4,095): s_tab = |b_1 - b_2| / 2. **Line, per cell:** |mean A-hat - 1| <= 0.5 sigma-bar + s_tab and
coverage of 1 in [0.53, 0.84]. **Twin (must read low):** DR4PG4's scaled shift (c = 0.75, reproduced in the known answer)
on the same skies fails the 0.5 sigma-bar mark (DR4PG4: -0.555 / -0.602). A cell that fails stage A is NO WORD (COMPANION
STATES); if both fail, the lane stops there and no large table is built.

### Fix 2: large tables and an error-inflation factor

**Stage B.** No-companion and companion tables from 16,384 skies of each kind (the same prior-draw jobs continued; one job
serves both templates). 32,768 only if the budget allows after stage E.

**Stage C, the error line.** On 200 calibration Newton skies (TW0, this lane's seeds, family CALNR, used for nothing else)
fitted with the stage-B tables at LC, the factor lambda = SD(A-hat) / mean(sigma_A), one number per cell. Frozen; from then
on every reported error of that cell is lambda sigma_A (K1, K2, K5-K8, twins, second-path line, data). K3 (SD / bound) is
graded as before.

## 3. Stage D: calibration on fresh grading skies

DR4PG4's section 7 lines, marks and twins unchanged except for the two fixes, on new grading skies (this lane's seeds,
counts as DR4PG4: NR 200, P 100, C 60, HI 30, LO 30, TC 60, K8m 100, K8f 100 per cell). Every twin must bite; a twin that
does not is replaced before grading by a planted error that it is built to catch, recorded in a departure committed
before grading.

Seeds: base 44,000,000,000 + family id x 10,000,000 + sample x 1,000,000 + k; srng [seed, 77, 0], crng [seed, 900 + id].
Family ids: CALNR 1, NR 2, C 3, HI 4, LO 5, P_BLc 10, P_BLa 11, TC_BLc 20, TC_BLa 21, K8m_BLc 30, K8m_BLa 31, K8f_BLc 40,
K8f_BLa 41.

## 4. Words

Per cell: **CALIBRATED** when stage A's line passes and every line of stage D passes (K1-K8, every twin with its bite,
second path); **NO WORD (COMPANION STATES)** when stage A fails; otherwise **NO WORD (the failed lines)**. Lane word:
CALIBRATED (the calibrated cells) if any cell is calibrated, else NO WORD.

## 5. Stage E: a data run

Only for a CALIBRATED cell, and only after the calibration table has been messaged to the coordinating session and it has
answered. Exactly once per cell, as DR4PG4 froze it (one loader extraction of the data ln vtilde, then the fits; data lines
goodness of fit p >= 0.01, second path within 0.3 of the error, A-hat inside the grid; words READ (POST HOC) / NO WORD), with
the error lambda sigma_A. Reported beside the number: the fitted companion fraction and the goodness of fit; a real boost
and contamination the forward model does not contain are given at equal strength; nothing is called a measurement of
gravity. If no cell is calibrated, no data velocity is read.

## 6. Machine

Up to 10 processes (memory free >= 40 %), at most 4 at 30-40 %, wait below 30 %; each <= 1.5 GB resident (prior-draw jobs
work on chunks of pairs and keep 16-bit histograms; tables built per node and sample in short child processes); nice 17;
swap not rising by more than 256 MB between checks; free disk >= 156 GB decimal; `work/` <= 10 GB. Wall budget 10 hours
from the first new table; cuts by a compute departure committed alone (BLa before BLc, 32,768 before 16,384), never the
known answers or twins.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
