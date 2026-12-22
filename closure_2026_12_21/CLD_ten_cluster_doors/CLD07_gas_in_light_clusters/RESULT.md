# CLD07: is eROSITA's gas scale right in light clusters?

**Word: NO POWER.** Light minus heavy = **+0.016 +- 0.036 dex** (needed for SCALE HOLDS: error 0.03 or less). No sweep changes the word. The scale itself is +0.003 +- 0.029 in light clusters and -0.014 +- 0.014 in heavy ones. The joint fit asks for +0.057; with the pointed instruments' own 0.02 that is 1.5 sigma away in light clusters (not excluded) and 2.9 in heavy ones.
Sign everywhere: lg(true gas / catalogue gas), positive = catalogue too low. Gas ratios do not depend on h or on the footing.

Two things on the side matter more for the joint fit than the graded number:
1. **eFEDS's gas is low, by about 0.14 dex** at the 2e14 row. The joint fit had assumed 0.03. At the 5e13 row the size is not known (0.0 to 0.26).
2. **The lightest third of the KiDS clusters has 0.15 dex more gas than listed,** because that third was picked by a noisy gas mass. That row has almost no weight.
The rows that carry most of form B's misfit, HSC and heavy KiDS, do **not** move (+0.02 and -0.02 dex).

## The graded test
| route | light - heavy | clusters (light, heavy) |
|---|---|---|
| 1, through eRASS1's own light (graded) | +0.016 +- 0.036 | 24, 123 pointed; 358 lensing |
| 2, pointed gas / catalogue gas directly | -0.014 +- 0.034 | 24, 123 |
| weighted straight line, errors in both (not graded) | -0.024 +- 0.015 | 188 |

- 20 sweeps give -0.024 to +0.043, all NO POWER. Heavy clusters below and above 100 counts agree (0.000 +- 0.019 and 0.000 +- 0.006).
- Without weights the catalogue falls behind in clusters with few counts (-0.039 +- 0.019 per factor ten, permutation p 0.009). The gas inferred from the light does so less (-0.019 +- 0.011).
- Closure: above 100 counts eRASS1 turns light into gas as XMM and Chandra do, within about 0.03 dex, between lg gas 13.0 and 14.0. Below 13.0 there are too few pointed clusters to say. Below 20 counts the catalogue's gas falls far behind its own light.

## Gas centres for the rows (true / catalogue; the KiDS and HSC predictions already hold +0.005)
| row | centre | row | centre |
|---|---|---|---|
| KiDS inner | +0.021 +- 0.021 | KiDS outer, light | +0.155 +- 0.029 |
| KiDS middle, cool | +0.059 +- 0.030 | KiDS outer, middle | +0.030 +- 0.024 |
| KiDS middle, mid | +0.019 +- 0.029 | KiDS outer, heavy | -0.011 +- 0.021 |
| KiDS middle, hot | +0.029 +- 0.027 | HSC, both rows | +0.022 +- 0.023 |
| eFEDS 2e14 | +0.144 +- 0.031 | eFEDS 5e13 | +0.144 +- 0.12 |

- The light row was checked with the deeper eFEDS data on 56 common clusters, sorted by catalogue gas in the same way: eFEDS / catalogue is +0.40 +- 0.12, 0.00 +- 0.05, -0.15 +- 0.03 (light, middle, heavy). With eFEDS's own offset taken off, this follows the values used here.
- eFEDS at 2e14, two routes: matched clusters +0.155 +- 0.028; eRASS1 at the same lensing mass +0.152. GPC1's -0.048 (eFEDS / eRASS1) missed that eFEDS is published for H0 67.74; at 70 it is -0.083 +- 0.033. About half of the offset is in the conversion: for the same light, core left out, eFEDS lists 0.06 to 0.09 dex less gas than XMM and Chandra.
- eFEDS at 5e13, the routes conflict: matched clusters, extrapolated, +0.26 +- 0.06; at the same lensing mass +0.01 to +0.07. The two mass scales may differ there (+0.10 +- 0.06).

## Joint fit, 17 rows, chi-square (p), h 0.672 / 0.686
| | form B, canonical | form B, alt | standard cosmology |
|---|---|---|---|
| before | 22.3 (0.17) / 20.4 (0.25) | 22.3 (0.17) / 20.4 (0.25) | 28.2 (0.04) / 26.1 (0.07) |
| **after (`shifts.json`)** | **19.2 (0.32) / 17.2 (0.44)** | **19.1 (0.32) / 17.2 (0.44)** | **20.0 (0.27) / 17.7 (0.41)** |
| KiDS and HSC changes only | 23.1 (0.15) / 21.0 (0.23) | the same | 29.8 (0.03) / 27.4 (0.05) |
| plan's line for eFEDS | 18.6 (0.35) / 16.7 (0.48) | the same | 18.8 (0.34) / 16.5 (0.49) |
| eFEDS +0.07 (conversion only) | 21.6 (0.20) / 19.5 (0.30) | the same | 27.5 (0.05) / 25.1 (0.09) |

Nearly all of the gain comes from the two eFEDS rows, and standard cosmology gains more than form B. The KiDS and HSC changes alone make both fits slightly worse. Form B's HSC rows still read +0.10 to +0.12 high.

## Checks
- Known answers: GS4 +0.0053 on 45 clusters (stored +0.0053), GDC1 +0.025 (+0.017, tolerance 0.015), GPC1 -0.0483 (-0.048): all pass. Mutation (light catalogue gas x 10^-0.06): rises by 0.060 to 2.1 sigma and changes the word, so it bites; permuted pointed gas: bites.
- Small bug in GS4: the Hubble rate for two tables is 2.3 % too high; corrected, its +0.005 becomes 0.000 +- 0.017.

## What could be wrong
- The strongest: the eFEDS offset goes through eRASS1's light. A published comparison (Turner et al. 2022, abstract) finds XMM and eFEDS light in excellent agreement on 29 clusters. Then only the conversion part, about +0.07, is left, and most of the gain in the joint fit goes.
- The light pointed clusters are near and bright; only three have fewer than 30 counts, where the KiDS light third has 27 in the median. Light from active nuclei would fool eRASS1 and eFEDS alike.
- The choice at 5e13 was made after the joint fit was seen (DEPARTURES A4), toward less gain for both models.

## What would decide it
XMM or Chandra gas masses for about 60 light clusters with few eRASS1 counts, not picked by X-rays; for eFEDS, the per-cluster XMM table of Turner et al. 2022 (arXiv 2109.11807, 29 clusters; not on disk, size not known).

Run: `python3 -I -B cld07_lib.py lam`, then `cld07_scale.py` (30 s), `cld07_rows.py` (15 s), `cld07_joint.py` (5 s). kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Adopts nothing, moves no gate word.
