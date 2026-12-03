# DR4AN2 result: frame-consistent direction split on both Gaia DR4 samples

**POST HOC. Information only.** No registered word changes: the 250 pc labels and DR4CS1 stay UNDECIDED on both footings,
and the registered anisotropy lines (checklist item 5, Amendment 2(f) / 10(d2)) stay without a reading. Nothing is adopted.
kappa = 1/2 FITTED. Footings never pooled. Errors are statistical (the larger of the quoted fit error and the scatter over
100 position-angle shuffles); the registered systematic error does not exist. Nothing here says the data confirm, support,
rule out or close anything.

Criteria `FROZEN_CRITERIA.md` (committed alone, bbce972692). Code and outputs f890d57f61 (`an2_data.out`, `an2_result.out`
hold every number). Departures D-AN2-01..03 (256 skies instead of 64; seeds; scoring script debugged on six partial skies).

## The words

| footing | combined Delta (both samples) | z | bare-law predicted split | bare-law power at 2 / 3 sigma | word |
|---|---|---|---|---|---|
| canonical | **-0.004 +- 0.054** | -0.08 | -0.0029 +- 0.0019 | 0.03 / 0.00 | **NO POWER** |
| alt | **-0.030 +- 0.055** | -0.53 | -0.0021 +- 0.0020 | 0.04 / 0.00 | **NO POWER** |

The bare law's power (3-4 % at 2 sigma) is at the false-alarm level that any zero-size split has, so the test cannot see the
bare law's split. Nothing points to a direction signal either: every z is below 1.

## Power

- The bare law with its own angle-dependent external-field kernel predicts a split of -0.003 +- 0.002 on both footings,
  against a measurement error of 0.054. That is about one-twentieth of a sigma. To reach 3 sigma would take about 12-16
  million pairs even at the prediction's upper bound (|pred| + 2 SE). At the registered E5 size (+0.0046, cross-check only)
  it would take about 25 million pairs. This sample has 20,527.
- The slight boost TP6 (1.0725 / 1.0900) is **isotropic as built**: it has no direction term, so its predicted split is zero
  by construction (measured in the mocks: +0.0010 / +0.0013 +- 0.0015). The derived TP6 with the bare kernel's angle shape
  predicts -0.0002 / +0.0016 +- 0.0016. Its power is 0.02-0.03 at 2 sigma.
- Newton plus DR4OF1's RUWE-linked companions predicts +0.0001 / +0.0014 +- 0.0025 (none, as expected).
- A direction-dependent boost the size of the planted twin (velocity x (1 + 0.2 mu^2) below 10^0.5 a0, split -0.12) would
  be seen at 2 sigma in 60 % of skies and at 3 sigma in 20 %.

## Predictions and measurements, statistic (a): gamma split = gamma_perp - gamma_par

Delta = data split minus the mean split of 256 conditioned Newton mock skies. Predictions = mean of (hypothesis - Newton)
over the same skies.

| sample | footing | data split | Newton mean | Delta +- sigma | bare law | bare avg | TP6 | TP6 x angle | companions |
|---|---|---|---|---|---|---|---|---|---|
| 250 pc | canonical | -0.0175 | -0.0079 | -0.010 +- 0.101 | -0.0044 | +0.0033 | -0.0000 | -0.0001 | +0.0003 |
| 250 pc | alt | +0.0250 | -0.0039 | +0.029 +- 0.102 | +0.0010 | +0.0015 | +0.0008 | +0.0026 | +0.0015 |
| shell | canonical | -0.0100 | -0.0080 | -0.002 +- 0.063 | -0.0024 | -0.0024 | +0.0014 | -0.0002 | -0.0000 |
| shell | alt | -0.0600 | -0.0059 | -0.054 +- 0.066 | -0.0033 | -0.0050 | +0.0015 | +0.0012 | +0.0014 |
| both | canonical | | | -0.004 +- 0.054 | -0.0029 | -0.0008 | +0.0010 | -0.0002 | +0.0001 |
| both | alt | | | -0.030 +- 0.055 | -0.0021 | -0.0030 | +0.0013 | +0.0016 | +0.0014 |

The standard errors of the predictions are 0.0015-0.0031. Every template prediction is within about 1.5 SE of zero, the
sphere average (which has no direction term) included.

Second path (one fit per class on all 20,527 pairs): Delta_U -0.021 +- 0.055 canonical, +0.014 +- 0.050 alt. Both are within
one sigma of the combined value: PASS.

## Other statistics

- (b) r_b split at 2-30 kAU (footing-free): 250 pc +0.028 +- 0.022 (z +1.29), shell -0.003 +- 0.015, both +0.007 +- 0.012
  (z +0.58). The bare law predicts +0.002. At 0.3-2 kAU (250 pc close pool, 14,899 pairs, reference from shuffles, no mock):
  -0.006 +- 0.013. The templates put almost nothing there. The shell has no close pool: NOT AVAILABLE.
- (c) Slope of gamma against cos^2 of the angle: both samples -0.085 +- 0.079 canonical, -0.045 +- 0.077 alt (z -1.08 /
  -0.58). The bare law predicts -0.004 / -0.009, the planted twin +0.19.
- (d) Null controls (raw splits). The number of the 20 random directions with |split| at or above the Galactic-centre one:
  250 pc 19 / 14, shell 19 / 10, union 14 / 18 (canonical / alt). So the Galactic-centre direction is not special. The field
  rotated 90 deg, (l, b) = (90, 0), gives z +0.93 / -0.11 (250 pc) and -0.98 / -0.65 (shell). No control shows a signal.

## Gate and twins

- K0 PASS: the frozen pipeline's own `main()` with the frame-consistent classes gives n_par 3,733 and DR4AN1 N5's numbers to
  every printed decimal (canonical -0.0175 +- 0.0911, alt +0.0250 +- 0.0946).
- TW3: putting the frame defect back (bearing from Galactic north) gives n_par 3,668 and +0.2075 / +0.1075, and the gate
  FAILS. Caught: PASS.
- TW4: flipping the classes of 74 pairs (1 %) makes the gate FAIL. Caught: PASS.
- TW1: the planted direction-dependent boost is recovered: combined Delta -0.121 +- 0.002 / -0.124 +- 0.002, slope +0.19.
  PASS.
- TW2: the planted isotropic 1.10 boost gives no split: +0.002 +- 0.002 / -0.002 +- 0.002. PASS.

## Plain-language summary

The direction test splits the pairs into two classes: those whose separation on the sky points along the line to the
Galactic centre, and those across it. Here that is done in one consistent frame on both DR4 samples. Neither sample shows a
difference between the two classes, and neither does the two combined (-0.004 +- 0.054 and -0.030 +- 0.055 in gamma). Random
directions on the sky give splits just as large. The test still cannot tell gravity from companions, because the project's
own bare law predicts almost no split in this statistic: about -0.003. Its kernel does depend on direction. But the sign
changes with separation (parallel pairs gain more at some radii, perpendicular pairs at others). Projection onto the sky
dilutes it further, so over the sample it nearly cancels. A split that small sits about twenty times below the error with
20,527 pairs, and seeing it would take millions of pairs. The slight-boost template has no direction term at all. Hidden
companions predict none. So all three explanations predict the same thing here, and the measurement matches all of them.
The word is NO POWER on both footings.

## Caveats

- The bare-law prediction carries the sign of the mock average and its SE (about 0.002). It sits within 1.5 SE of zero and has
  the opposite sign to the registered E5 size (+0.0013 to +0.0046). The two agree that the split is far below any error
  reachable with DR4.
- The bare kernel is symmetrised in mu (B(mu) + B(-mu)) / 2 because the statistic is axial. The field direction is taken
  toward the Galactic centre at every pair; across 500 pc it turns by at most about 3.5 deg.
- TP6 x angle is a derived construction, not a built template.
- The mock Newton scatter of the split (0.077 / 0.058) is smaller than the shuffle scatter (0.101 / 0.063). The larger value
  is used, as frozen.
- The 0.3-2 kAU statistic has no mock reference, and none exists for the shell.
- The fit bootstrap is not common across hypotheses (D-AN2-02). This adds noise to the predictions, which the SEs include.
- The 250 pc split uses the generator state recorded from the pipeline's own run, so it equals DR4AN1 N5. The shell and union
  use a fixed seed.
