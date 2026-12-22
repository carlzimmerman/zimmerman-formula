# CLD03 result: eFEDS against XXL

**Word: RECONCILED, but FRAGILE (form B and standard cosmology, both h).** On one footing the gap at the same baryon mass is +0.083 +- 0.076 dex (1.1 sigma; standard cosmology +0.069 +- 0.072), down from 0.31.
**It closes mostly because XXL goes up, not because eFEDS comes down.** XXL moves from -0.03 to +0.13 dex above form B. Both samples now say the same thing: lensing weighs light clusters more than form B predicts. This does not help form B on light clusters.
**Why fragile.** Without the light-to-gas step (1.8 sigma on its own) the gap is +0.134 (PARTLY); the second route gives +0.18 +- 0.08 (PARTLY). The test is weak: a real gap of 0.2 dex is not excluded.

kappa = 1/2, 5.41 and L* FITTED. Canonical and alt give the same numbers here (checked, no difference), not pooled. Information only; adopts nothing; moves no gate word. The plan was hashed before any graded number but was not blind (it lists what was seen).

## Where the 0.31 dex goes, one step after another (form B, h 0.672)
| step | gap left |
|---|---|
| the two stored rows, each in its own unit | +0.306 |
| clusters on both sides, matched in baryons and redshift, stored recipe | +0.230 |
| XXL masses bias-corrected and calibrated on the sample (M500,MT), mean of logs (a) | +0.116 |
| radius and stars taken at the HSC mass instead of Eckert's (b, f) | +0.109 |
| eFEDS gas brought from H0 67.74 to 70 | +0.146 |
| light-to-gas conversion put on one scale (c) | +0.094 |
| X-ray selection, from the mock (d) | +0.083 |

One at a time from the +0.230 base: posterior median -0.002; shear bias alone -0.024; M500,MT -0.077 (with mean of logs -0.114); stack-like shear fit -0.176; radius -0.010; stars -0.018; no redshift matching +0.006; H0 frame of the gas +0.029.
- **Statistic (a), the main cause.** XXL's single-cluster masses are posterior centres from very noisy shear (typical signal-to-noise 1.1). A mock with known masses returns -0.075 +- 0.054 dex for that statistic; the data show -0.077.
- **First step.** The eFEDS rows are a relation at fixed true mass in shear-band units. The eFEDS clusters at the same baryon mass read 0.056 lower at the 2e14 row and 0.064 higher at the 5e13 row.
- **Gas (c).** At the same luminosity, radius and temperature eFEDS lists 0.053 +- 0.030 dex less gas than XXL (0.039 +- 0.027 at fixed gas mass). This is the same offset lane CLD07 reports (about 0.07 in the conversion). **It is NOT in shifts.json**, nor is the H0 step. shifts_gas.json shows both and must not be added to CLD07's.
- **Selection (d) is small:** +0.012 dex, from -0.005 to +0.025 for gas scatter 0.074 to 0.39.

## Second route
The two papers' gas relations at fixed HSC mass, same predictor: +0.205 at 2e14, +0.157 at 5e13 (standard cosmology +0.174, +0.110). At fixed mass XXL's XMM gas is 0.23 and 0.16 dex above eFEDS's eROSITA gas. This route has no H0 step, no light-to-gas step and no selection step, so it should be compared with the +0.11 to +0.15 of the middle rows.

## Shared joint fit (17 rows), before and after shifts.json
| model | h | before | after | mass trend b, after |
|---|---|---|---|---|
| form B (both footings) | 0.672 | 22.30, p 0.173 | 18.33, p 0.368 | +0.12 +- 0.06 |
| form B (both footings) | 0.686 | 20.42, p 0.253 | 16.34, p 0.500 | +0.13 +- 0.06 |
| standard cosmology | 0.672 | 28.15, p 0.043 | 23.58, p 0.131 | +0.13 +- 0.04 |
| standard cosmology | 0.686 | 26.10, p 0.073 | 21.42, p 0.208 | +0.13 +- 0.04 |

Both models gain about the same (4.0 to 4.7), so this does not choose between them. The gain has a price: the fit pulls the shared HSC shear scale harder (form B +1.2 to +1.9 sigma), and the trend with mass, flat before, is now 2 sigma for form B and 3 sigma for standard cosmology.
Shifts at h 0.672, form B: XXL +0.166 (extra error 0.035), eFEDS 2e14 -0.039, eFEDS 5e13 +0.023. Standard cosmology: +0.188 (0.028), -0.031, -0.001. The XXL shift for standard cosmology is a difference inside this lane's simpler version of it, which reads -0.019 where the stored row has -0.046.

## Checks
- Known answers. PASS: eFEDS gas radius is R500 of the lensing mass (0.0001 dex); three stored rows return to 1e-4; eFEDS gas relation with upper limits kept as limits, 1.24e13 against 1.08 +- 0.13e13 (15 per cent high, 1.2 sigma); eFEDS against itself 0.003; mock without scatter 0. Form B's mass is read from a table: worst error at one random point 0.013 dex, 0.001 on the XXL row.
- **FAIL: the planned stack-like XXL fit** (5.1 against the published 8.7 +- 0.8). As the plan orders, M500,MT became the primary mass. A repaired version, re-anchored on that published stack, returns the two class stacks (9.4 against 9.7; 7.0 against 6.4) and is only the second statistic: XXL +0.132 +- 0.089, the same as the primary.
- Mutation bites (exit 1): shuffled eFEDS masses raise the scatter of the ratio from 0.095 to 0.367; eFEDS gas lowered by 0.20 dex moves the gap by +0.14.
- Sweeps: 13 of 14 keep the word, one of them only just (gap +0.044 to +0.100, the limit being 0.10); leaving out the gas step does not.

## What would change it
- A light-to-gas step shown to be real cluster shape and not a conversion: PARTLY, +0.134.
- M500,MT and the repaired stack use the same HSC shear, so they are not independent. An error in that shear shared by both surveys cancels in the gap but not in the +0.13.

## Not done, and needed
- The H0 67.74 frame of the eFEDS gas is taken from lane CLD07, not checked here (Bahar et al. 2022's text is not on disk). The two papers' gas composition (up to 0.016 dex) is only in the error. No independent second code.
- Would help, not looked for: shear profiles of the single XXL clusters (Umetsu et al. 2020), to replace one signal-to-noise number per cluster.

Files: `cld03.py` (main, about 40 s; `--mutate`), `cld03_core.py`, `cld03_lib.py`, `cld03_shear.py`, `cld03_mock.py`, `cld03_ktable.py`; `run_output.txt`, `results.json`, `shifts.json`, `joint_after.txt`; `DEPARTURES.md`.
