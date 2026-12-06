# DR4PG5 result: does the slight-boost template's planted-sky bias keep falling with more node skies?

POST HOC (the data velocities were seen by DR4PG1). Mock skies only: no data velocity was read in this lane. The
registered Gaia DR4 wide-binary label stays UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here confirms, supports, rules out, proves, closes or
favours anything.

## The word

**STAGE 1 WORD: STILL FALLING, MARK NOT REACHED.** Stage 2 (the TP6 calibration and a data run) does not run.

| family | word (largest K: 32,768, by D1 / D2) |
|---|---|
| P_TP6c | NO WORD: the last doubling moves 0.011, inside the block scatter of 0.020, but the one before moved 0.068 |
| K8f_TP6c | STILL FALLING, MARK NOT REACHED: the last doubling lowers b by 0.030, against a scatter of 0.008 |

## What was measured

Bias b(K) = (mean A-hat - truth) / sigma-bar. The unit is the 2,048-sky sigma-bar (DR4PG4's), on the same 100 planted skies
per family, with tau = 0.001 and c = 0.75. Tables use the first K node skies, as DR4PG4.

| K | P_TP6c | K8f_TP6c | block scatter s(K), P / K8f |
|---|---|---|---|
| 1,024 | +0.726 | +1.398 | 0.079 / 0.033 |
| 2,048 | +0.517 | +0.820 | 0.056 / 0.023 |
| 4,096 | +0.363 | +0.473 | 0.040 / 0.017 |
| 8,192 | +0.290 | +0.360 | 0.028 / 0.012 |
| 16,384 | +0.223 | +0.303 | 0.020 / 0.008 |
| 32,768 | +0.211 | +0.274 | 0.014 / 0.006 |

**The scatter column.** s(4,096) is the standard deviation of four disjoint 4,096-sky tables. P_TP6c reads +0.363,
+0.446, +0.394 and +0.363; K8f_TP6c reads +0.473, +0.497, +0.513 and +0.489. It is scaled to other K by
sqrt(4,096 / K). The check with disjoint 16,384-sky blocks was not run (D1).

**The planted skies' own sampling error.** It is about 0.11 sigma-bar and is common to every K, because every K is fitted on
the same 100 planted skies.

**Fits through all six points, weighted by 1 / s(K)^2.** None was preferred in advance. The coordinating session
reproduced them independently.

| form | P_TP6c | K8f_TP6c |
|---|---|---|
| b_inf + c / K | floor +0.196, chi2 1.9 | floor +0.232, chi2 10.9 |
| b_inf + c / sqrt(K) | floor +0.099, chi2 2.6 | floor +0.059, chi2 189 |
| a K^-p (no floor) | p = 0.35, chi2 5.7 | p = 0.47, chi2 237 |

**The longer ladder fits the 1 / K form with a floor near 0.2 best, on both families.** This answers the coordinating
session's erratum on DR4PG4. That erratum said the three-point floor was not measured, and that the no-floor forms fitted
those three points closer. With six points out to 32,768 skies, the no-floor forms fit far worse on K8f_TP6c (chi2 189 and
237 against 10.9). The bias falls ever more slowly and does not reach the 0.1 mark by 32,768 skies.

## Information line I2

Added by the coordinating session after the word was read (D4). It is information only and changes no word.

The question: is the level near 0.2 the luck of the 100 planted skies? I drew 300 new planted skies per family with the
natural next seeds (k = 100-399) and fitted them with the same tables.

| family, K | original 100 | new 300 | all 400 |
|---|---|---|---|
| P_TP6c, 4,096 | +0.363 +- 0.109 | +0.354 +- 0.058 | +0.356 +- 0.051 |
| P_TP6c, 32,768 | +0.211 +- 0.116 | **+0.179 +- 0.058** | +0.187 +- 0.052 |
| K8f_TP6c, 4,096 | +0.473 +- 0.100 | +0.338 +- 0.054 | +0.372 +- 0.047 |
| K8f_TP6c, 32,768 | +0.274 +- 0.069 | **+0.173 +- 0.041** | +0.198 +- 0.036 |

**Reading frozen in D4, at K = 32,768: in both families the new 300 alone reproduce a positive level more than 2 standard
errors from zero** (3.1 and 4.2 standard errors). The level near 0.2 is not the luck of the first 100 skies. With 400 skies
it is +0.19 +- 0.05 and +0.20 +- 0.04 sigma-bar at 32,768 node skies.

The twin passed. 100 skies planted at A = 1.2 and read against truth 1 give +1.80 +- 0.12 sigma-bar. Their mean A-hat is
1.199, against an expected 1.220 +- 0.014, so the offset shows, as it must.

## Information: BLc Newton-sky lines with 16,384-sky tables

This line gates nothing. It used DR4PG4's fresh NR skies.

| line | 16,384-sky tables | DR4PG4 (2,048-sky tables) |
|---|---|---|
| K3: SD / sigma_CR(L2) | **1.090**, inside 25 % | 1.313 |
| K2: coverage of 0 (band 0.63-0.73) | 0.620 | 0.605 |
| SD / sigma-bar | 1.15 | |

More table skies bring the scatter close to the bound, so table noise is most of what failed K3. The reported error still
runs about 15 % under the scatter, so K2 stays just outside its band.

## Known answer, twin, and a DR4PG4 finding

**Known answer (D3).**
- The 2,048- and 4,096-sky tables built here equal DR4PG3's and DR4PG4's bit for bit.
- The rebuilt table pipeline reproduces DR4PG4's 4,096-sky table bit for bit.

**The DR4PG4 finding.** DR4PG4's stage B ran at c = 1, not its frozen 0.75: its script passed no companion-shift factor.
- At c = 1 every per-sky fit here equals DR4PG4's (600 fits, max |difference| 0), and its printed biases are reproduced.
- At c = 0.75 the same points read 0.002-0.04 sigma-bar higher.
- Reported to the coordinating session; DR4PG4's folder is not edited.

**Mutation twin.** Swapping nodes 0.75 and 1.5 changes the table by 4.1 and the mean A-hat by 0.30, so it fails the known
answer, as it must.

## Departures and machine

All are in `DEPARTURES.md`, each committed alone before use.
- **D1:** the ladder stops at 32,768 and the disjoint 16,384 check is dropped. Node-sky jobs took 8-15 minutes each beside
  another lane and a 40 GB local model.
- **D2:** the coordinating session's budget change (9 h; up to 8 processes).
- **D3:** the known answer at c = 1.
- **D4:** the information line I2.

**Machine-rule breaches, stopped, fixed and committed; no number was read from a run that breached:**
- Table builds reached 2.72 GB resident (in the parent) and then 3.17 GB (in one child), over the 1.5 GB cap.
- Fixed by building per node and sample in short children; the new build peaks at about 1.35 GB.
- Fit and histogram workers stayed at or under 1.37 GB.

`work/` ends at 1.0 GB. Histograms and tables were deleted after use; they are regenerable from the seeds.

## Compute

From every stage log, completed jobs only; work in flight at the stops is not counted.

| stage | CPU (s) | notes |
|---|---|---|
| Node-sky histograms, ladder | 65,100 | groups 0-7 to 32,768 |
| Histograms regenerated for I2 | 38,800 | |
| Known answer | 6,990 | c = 0.75 |
| Known answer | 6,770 | c = 1 |
| Ladder and blocks | 12,760 | |
| BLc information | 19,330 | |
| I2 fits | 18,600 | |
| I2 skies | 150 | |
| **Total** | **about 168,500** | |

Wall: about 8.2 h, 21:46 to 05:56 local.

The lightest re-run is `python3 -I -B pg5_stage1.py --step report`. It recomputes the words and the three fits from
`pg5_stage1.json` in seconds. `pg5_i2.py --step report` does the same for I2 from the fit files under `work/fits`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
