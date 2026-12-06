# DR4PG4 result: DR4PG3's per-pair estimator with its two named faults fixed

**POST HOC with respect to the data velocities (seen by DR4PG1). Information only. No data velocity entered this lane:
no cell passed its calibration, so there was no data run.** The registered Gaia DR4 wide-binary label stays UNDECIDED on
both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing
here says the data confirm, support, rule out, prove, close or favour anything.

## The word

| cell (template, footing) | word | what decided it |
|---|---|---|
| BLc (bare law, canonical) | **NO WORD** | calibration fails K2, K3, K7 on fresh skies |
| BLa (bare law, alt) | **NO WORD** | calibration fails K2, K3, K7, K8 and twin b's bite on fresh skies |
| TP6c (slight boost, canonical) | **NO WORD** | stage B: the bias scales as noise but has a floor of about 0.2-0.26 sigma-bar, above the frozen 0.1, so no sky count fixes it |
| TP6a (slight boost, alt) | **NO WORD** | as TP6c (the frozen rule covers both TP6 footings) |

**The per-pair template route has now failed its own calibration in three lanes (DR4PG2, DR4PG3, DR4PG4).** Each failure
points to one missing input:
- **DR4PG2:** the template's response inside the forward model (a one-step shift read a planted boost 6-20 % low).
- **DR4PG3:** a treatment of the sparse tails of the node densities. The taper biased BL by 0.5-0.7 sigma-bar.
- **DR4PG4:** node and companion tables whose own noise is negligible beside the data, in both bias and variance.
  - With the taper made small, the no-companion tables' tail noise enters the fit. The scatter is 12 % above the reported
    error and about 30 % above the bound (K2, K3).
  - TP6 keeps a +0.2 sigma-bar bias that more skies do not remove.
  - The companion states under a template still need a planted density, not a shift scaled by a calibration factor (K7).

## What was fixed, by the frozen rules

1. **(a) Taper scale, chosen from mock skies only.**
   - Candidates, largest first: 0.01, 0.003, 0.001, 0.0003, 0.0001.
   - Selection on DR4PG2's NR 0-59, verification on NR 100-159 (D1: 60-sky halves).
   - 0.01 fails selection (BLc -0.59, BLa -0.74, TP6a -0.26 sigma-bar). These are DR4PG3's committed fits of the same
     skies, shown identical bit for bit.
   - 0.003 fails on BLa (-0.26).
   - 0.001 passes selection: -0.03 / -0.09 / +0.08 / +0.10 for BLc / BLa / TP6c / TP6a, SD/sigma-bar 0.87-0.90.
   - 0.001 passes verification: -0.07 / -0.14 / +0.09 / +0.04, SD/sigma-bar 0.90-1.02.
   - **tau = 0.001 frozen.**
2. **(b) Sampling-noise test on TP6c,** at tau 0.001. The node tables from this lane's histograms at 2,048 skies reproduce
   DR4PG3's exactly. The planted-sky bias with 1,024 / 2,048 / 4,096 node skies:

   | family | K = 1,024 | K = 2,048 | K = 4,096 | step ratio | b_inf |
   |---|---|---|---|---|---|
   | P_TP6c | +0.716 | +0.514 | +0.362 | 1.33 | +0.261 |
   | K8f_TP6c | +1.361 | +0.815 | +0.471 | 1.58 | +0.199 |

   Bias is in sigma-bar. The bias falls steadily and the step ratios are inside the frozen [1, 4], so the reading is SCALES
   AS NOISE. The fit b(K) = b_inf + c / K leaves the floor b_inf shown in the last column. That floor is above the frozen
   0.1, so no K* of 4,096 / 8,192 / 16,384 reaches it. TP6 is NO WORD on both footings, and BL proceeded alone.

   In plain words: half or more of DR4PG3's TP6 excess at 2,048 skies is table noise. A remainder of about 0.2-0.26
   sigma-bar does not go away with more skies.
3. **(c) Companion shift.** At tau 0.001 the old TC skies still read low at c = 1: BLc 0.903 (-2.19 sigma-bar), BLa 0.913
   (-2.35). With c = 0.75 they pass K7's rule: 0.976 (-0.50) and 0.983 (-0.42). **c = 0.75 frozen.** It is a calibration
   factor, not a derivation.

## Calibration on fresh skies (BL cells; seed base 43e9; sigma-bar units; marks as DR4PG3)

| line | BLc | BLa |
|---|---|---|
| K1 Newton / planted (0.2) | +0.04 / -0.09 PASS | -0.02 / +0.08 PASS |
| K2 coverage Newton / planted (0.63-0.73) | **0.605** / 0.660 FAIL | **0.600 / 0.790** FAIL |
| K3 SD / sigma_CR(L2) (within 25 %) | **1.313** FAIL (0.0474 vs 0.0361) | **1.282** FAIL |
| K4 Newton p < 0.05 (<= 10 %) | 2.5 % PASS | 2.5 % PASS |
| K5 C mean / coverage | +0.34 / 0.667 PASS | +0.33 / 0.683 PASS |
| K6 HI / LO | -0.86 / +0.61 PASS | -0.89 / +0.58 PASS |
| K7 template + companions (0.5) | **0.974, -0.555** FAIL | **0.976, -0.602** FAIL |
| K8 off-grid / floor (0.2) | +0.07 / +0.02 PASS | **+0.214** / +0.09 FAIL |
| twin a; bite with the other footing | -0.09 PASS; -5.2 PASS | +0.08 PASS; +5.0 PASS |
| twin b; bite at L2 (abs >= 1) | +0.34, 5 % PASS; -2.21 PASS | +0.33, 5 % PASS; **-0.70 FAIL** |
| twin c; bite L0 | +0.06; +32.0 PASS | +0.06; +33.3 PASS |
| twin d; bite L0 | 0.00; -6.9 PASS | 0.00; -7.1 PASS |
| second path mean / SD (0.1 / 0.3) | +0.033 / 0.098 PASS | +0.041 / 0.095 PASS |

**What changed against DR4PG3.** The planted boost is now recovered. BLc's K1 went from +0.64 to -0.09 sigma-bar, and K8
from +0.42 to +0.02.

**The price is variance.**
- On the fresh Newton skies, SD/sigma-bar is 1.12. The scatter is 28-31 % above the information bound.
- The selection halves had shown 0.87-1.02, inside the frozen guard [0.8, 1.25].
- A smaller taper lets the noisy tails of the node tables into the fit. They add scatter that the sandwich error does not
  count.

**Template plus companions** improved from DR4PG3's 0.907 / 0.914 to 0.974 / 0.976 with c = 0.75, but stays 0.55-0.60
sigma-bar low against the 0.5 mark.

The calibration lines were not run for TP6 (stage B decided TP6), so no fresh TP6 sky was graded.

## Two readings

No data number exists in this lane, so there is no excess to read. For DR4PG1's earlier number, this lane adds the
following at equal weight. A real boost is now recovered on mocks without bias in the bare law. Contamination the forward
model does not contain is still untested on data, because the estimator's error is not yet calibrated. DR4PG1's 1.1065 /
1.1071 are not a measurement.

## Departures and compute notes

All are in `DEPARTURES.md`, each committed alone before use.

- **D1 (compute):**
  - tau 0.01 is taken from DR4PG3's identical fits.
  - Stage A uses 60-sky halves.
  - Order: BL first, TP6 after.
- **D2 and D3:** the coordinating session's machine guards (process counts, memory and disk floors).
- **C1, C2:** one-off loader runs.
  - The light pair configuration, with no velocity.
  - The sky inputs reduced to the forward model's columns: star 1's proper motion and the system's radial velocity as
    systemic motion, never star 2's.
  - An asserted column list, with a planted-column twin that failed as it must.
  - A bit-for-bit known answer against DR4PG1, DR4PG2 and DR4PG3 skies.
- **C3, C4, C5:** process counts and the wall extension.
- **Resident-memory breaches, all reported and fixed:**
  - The BL companion-population V skies reached 1.5-2.0 GB.
  - Second-path fits in BLc's calibration reached 2.4 GB; this was fixed by blocked table access, 1.0 GB after.
  - The TP6c node skies reached 1.52 GB.

## Compute

| stage | CPU | wall | notes |
|---|---|---|---|
| Stage A | 11,500 s | 53 min | three halves at 4 processes |
| Stage C | 2,800 s | 14 min | |
| Fresh BL skies | about 1,600 s | | |
| BLc calibration | 13,300 s | 58 min | 4 processes |
| BLa calibration | 8,100 s | 68 min | 2 processes |
| Stage B node skies | 2,100 s | 18 min | |
| Stage B tables | | about 5 min | |
| Stage B fits | 5,900 s | 50 min | |
| Loader runs | | 2 x 30 s | |

- In all, about 45,000 CPU-s.
- About 5.6 h of wall from the criteria commit, including about 30 minutes held by the machine guard while the local
  model was resident.
- `work/` ends at 3.1 GB, git-ignored. The stage-B histograms and the 1,024-sky tables were deleted after use.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
