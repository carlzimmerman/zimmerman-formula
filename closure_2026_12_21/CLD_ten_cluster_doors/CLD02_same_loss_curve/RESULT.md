# CLD02 RESULT: one published loss curve does not make all 17 cluster rows fit, in either model

**Words. Form B, rule 5 as written: CONSISTENT; LOSS CURVE NO CHANGE [FRAGILE], just short of HURTS. Standard cosmology: TENSION; LOSS CURVE HURTS [FRAGILE].**
With all 17 rows every variant of the curve raises the chi-square, in both models. The main reason is one contradiction: XXL and eFEDS 2e14 have the same solved mass (1.1e14) but read 0.28 dex apart, so no curve that depends on mass alone can fit both.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings side by side, never pooled. Using this reading of rule 5 is Carl's decision.

## What was done
Both models give a cluster of known baryons the same mass, M500 = M_b(<R500) / (d(M500) x 0.157), with the gas moved to the solved R500. The retained share d was fixed in PLAN.md before grading. It comes from 197 pointed clusters in four samples and two published relations, all with hydrostatic masses (no lensing), plus SBC1's stars:
lg Mgas = 12.954 + 1.209 lg(M500 / 1e14) at h 0.7; level +-0.021, slope +-0.025, scatter 0.061 dex. At h 0.672, d = 0.70, 0.76, 0.84, 0.93, 1.02 at 5e13, 1e14, 2e14, 4e14, 7e14.

## Joint test, 17 rows (h 0.672 / 0.686)
| | chi-square | p | mass trend b |
|---|---|---|---|
| form B, stored (JCF1) | 22.30 / 20.42 | 0.173 / 0.253 | +0.00 / +0.01 +- 0.06 |
| form B, loss curve, canonical | 26.55 / 24.12 | 0.065 / 0.116 | -0.15 / -0.13 +- 0.06 |
| form B, loss curve, alt | 26.54 / 24.12 | 0.065 / 0.116 | as canonical |
| standard, stored (JCF1) | 28.15 / 26.10 | 0.043 / 0.073 | +0.05 / +0.05 +- 0.04 |
| standard, loss curve | 35.09 / 33.26 | 0.006 / 0.010 | -0.07 / -0.07 +- 0.04 |
b > 0 means light clusters weigh more per baryon than the model says. The curve over-corrects in both models.
- **Without XXL** the curve suits both. Form B 16.46 / 14.52 -> 12.25 / 9.87 (p 0.73 / 0.87, HELPS); standard 21.49 / 19.37 -> 17.61 / 15.58 (p 0.35 / 0.48, NO CHANGE, just short of 4). The stored trend is then +0.13 +- 0.07 and +0.11 +- 0.05, about what a loss curve asks for.
- **Without eFEDS** it hurts both. Form B 19.66 / 17.98 -> 26.39 / 23.97 (p 0.034 / 0.066); standard 17.39 / 15.47 -> 31.35 / 29.50 (p 0.008 / 0.014).
- XXL carries the rise: it adds 5.8 -> 14.3 (form B) and 6.7 -> 17.5 (standard). eFEDS 5e13 improves, 1.2 -> 0.1 and 5.8 -> 0.1.

## Rows, log10(data / prediction) at h 0.672: stored -> with the curve (row error)
| row | form B | standard |
|---|---|---|
| KiDS inner | -0.052 -> -0.086 (0.051) | -0.110 -> -0.108 (0.048) |
| KiDS middle, cool / mid / hot | +0.183, -0.036, +0.028 -> +0.069, -0.084, +0.010 (0.06 to 0.12) | +0.054, -0.049, -0.018 -> +0.038, -0.047, +0.011 |
| KiDS outer, light / middle / heavy | +0.180, +0.161, +0.090 -> -0.006, +0.071, +0.088 (0.27, 0.13, 0.04) | +0.013, +0.059, +0.050 -> -0.029, +0.053, +0.091 |
| HSC outer | +0.141 -> +0.132 (0.029) | +0.071 -> +0.102 (0.028) |
| HSC 0.5-1.4 Mpc | +0.124 -> +0.112 (0.021) | +0.085 -> +0.112 (0.021) |
| eFEDS 2e14 | +0.273 -> +0.188 (0.072) | +0.182 -> +0.189 (0.035) |
| eFEDS 5e13 | +0.389 -> +0.221 (0.126) | +0.267 -> +0.200 (0.051) |
| XXL | -0.033 -> -0.095 (0.046) | -0.046 -> -0.092 (0.046) |
| LoCuSS / CCCP | -0.026, -0.028 -> +0.022, +0.025 (0.015, 0.018) | -0.032, -0.033 -> +0.029, +0.031 (0.016, 0.019) |
| CLASH / SPT / X-COP | -0.045, -0.026, -0.016 -> +0.022, +0.025, +0.007 | -0.001, -0.060, -0.020 -> +0.081, -0.011, -0.006 |

## Read with care
- **Do not rank the models by these chi-squares.** The stored eFEDS errors for standard cosmology are half of form B's. With the same errors in both, the stored fits change order: form B 22.3 / 20.4 against standard 19.5 / 17.6 (form B's errors), or 30.6 / 28.0 against 28.2 / 26.1 (standard's).
- With the curve form B stays lower, 26.6 / 24.1 against 32.5 / 30.7, or 27.0 / 24.6 against 35.1 / 33.3. Both models now have the same masses by construction, so that gap comes from halo shape, distances and error terms, not from gas loss. I did not trace it.
- Standard cosmology's HURTS is measured against JCF1's rows, which read the gas inside the catalogue's radius. With a fixed 10 % loss read inside the solved radius the fit is 41.5 / 40.2 (form B's rows 25.6 / 22.7). Against that, the curve lowers standard cosmology by 6.4 / 6.9. The radius step hurts, not the curve.
- Above 6e14 to 7e14 the curve has d > 1, which neither model allows. Capped: form B 24.4 / 22.1, standard 31.8 / 29.7, both NO CHANGE.
- The curve rests on hydrostatic masses, so the heavy pointed rows now test that mass scale more than the loss of gas.

## Brackets (form B; standard)
Hydrostatic bias 20 %: 25.2 / 23.2; 31.7 / 30.2 (both NO CHANGE; I expected it to hurt). Level +0.021: 28.3 / 25.7 (HURTS); 37.1 / 35.2 (HURTS). Level -0.021: 25.4 / 23.1; 33.6 / 31.9 (HURTS).
Magneticum simulation (Angelinelli et al. 2023, arXiv 2305.09733, eq. 12 and table A.2: d = 0.821 (M500 / 7.1e14)^-0.051, light clusters keep more): 35.7 / 31.5 (TENSION, HURTS); 56.3 / 53.8 (INCONSISTENT, HURTS). One simulation only, so this says little about simulations in general.
Steeper loss from optical stacks (Popesso et al. 2024), printed only: 33.0 / 30.5; 40.4 / 38.6. With the curve's own shared errors: 25.3 / 23.1; 33.3 / 31.6.
X-ray selection: picked clusters hold 0.02 to 0.05 dex more gas than average. If the calibrators were complete, rows rise by 0.013 to 0.045 dex and the fits get worse (32.3 / 29.8; 43.1 / 41.2). If they were picked the same way, about +0.004 dex and no change.

## Checks
Known answers PASS: JCF1's stored rows to 0.0004 dex, form B's to 0.0000, CFF1's layout-2 responses to 0.0022 (limit 0.02). Mutation BITES: with the trend reversed eFEDS 5e13 moves up, b goes to +0.30 and +0.37, chi-square to 67.5 and 156.6.
Second route PASS: closed-form halo lensing with another root finder agrees to 0.0001 dex (only the lens weight is taken from the first route; standard cosmology, HSC outer and both eFEDS rows, h 0.672); chi-square by fitting every shared offset agrees to 1e-14. Not done by a second route: form B's shifts, KiDS and the pointed rows (known answers only).

## What it means and what would change it
A normal loss curve worsens the fit of standard cosmology's usual picture as much as that of rule 5 as written. That is a strain on both, not a failure of either: it hangs on XXL. A second lensing or gas measurement of the XXL clusters, or of eFEDS against XXL at 1e14, would decide it.
Files: cld02_curve.py (10 s), cld02_grid.py (26 min in all), cld02_grade.py (main, 95 s), cld02_extra.py (30 s); outputs beside them; shifts.json holds the primary curve, variants.json the rest; DEPARTURES.md.
