# QW19_COMBINED_RESIDUAL — REPORT

**Word: COMBINED-FOUND / COMBINED-FOUND** (canonical / alt), criteria b20f51c078, committed alone first.

At fixed stellar mass, and after removing the estimator's N-bias and the richness and systematics terms, a
group's environment predicts form B's velocity-dispersion residual on the untouched half of the sky. The
grade gives z = +27.1 and R^2_B = 0.078. The stable features are **quiescent fraction (+)**,
**magnitude gap (+)** and |v_central| / sigma (-).

Controls: K1 null 0/200; K2 injection PASS; T1 twin caught; `qw19_check.py` CHECK OK.

**This is a pointer, not a gravity result. It adopts nothing and changes no gate word.**

## Numbers (identical on both footings, D3)

| item | value |
|---|---|
| groups | 13,226 (A 6,953 / B 6,273); 0 dropped by the mock rule |
| estimator bias (50 Gaussian mocks) | median -0.018 dex (5-95%: -0.056..+0.010) |
| K4: residual vs richness on B | +0.0040 dex per member (z +10.4) before the mocks; +0.0036 (z +10.4) after. The mocks do not remove the richness trend; step 2's nuisance fit does |
| A-trained Lasso (1-SE alpha 6.87e-3) | F4 +0.0322, F7 +0.0152, F12 -0.0110, F10 +0.0025, F9 -0.0048 dex per SD |
| **graded on B** | rho +0.287, jackknife SE 0.0106, **z +27.1**, **R^2_B 0.078** (A in-sample 0.081) |
| B-only Lasso | F4 +0.0318, F7 +0.0117, F12 -0.0142 -> stable {F4, F7, F12} |
| secondary boosting (printed) | R^2 A 0.197, B 0.087 |
| K2 (0.05 dex x F6 injected) | COMBINED-FOUND, F6 stable -> PASS |

## Red team (D4, printed, not graded)

| model | z on B | R^2_B |
|---|---|---|
| all physics features minus F12 (circular: sigma in its denominator) | +24.4 | 0.064 |
| **F4 quiescent fraction alone** | **+17.9** | **0.049** |
| F7 magnitude gap alone | +7.5 | 0.013 |
| F12 alone | +9.2 | 0.014 |

The finding does not rest on the circular feature. **Quiescent fraction carries most of it.**

- Groups richer in quiescent galaxies move faster than their stars predict under form B, at fixed stellar
  mass: +0.032 dex in sigma per SD of quiescent fraction, about 1.35x in dynamical mass per SD.
- Fossil-like groups, with a large magnitude gap, do the same.

## What it can mean (each is a separate test; none is done here)

1. **Uncounted baryons.**
   - Hot gas: quiescent and fossil groups are the X-ray-bright, hot-gas-rich ones. This lane counts stars only.
   - Heavier stellar mass-to-light in old populations: the record's SNL1 needs 2.1x Chabrier on SLACS
     early-type lenses.
   - Either would make this an accounting effect, not gravity.
2. **The environment-carried second argument.** If the effect survives hot gas and IMF, a quantity tied to
   the group's stellar age or dynamical state enters the law. That is the shape EXTERNAL_ASSESSMENT_2026_12_14
   asked for.

## Decider (a new lane, its own frozen criteria)

Add each group's hot-gas mass (an X-ray group catalogue or eRASS stacking by quiescent-fraction bin) and an
old-population M/L allowance. Then re-grade F4. The second argument is a live lead only if F4's z on B stays
above 5 after both.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
