# RAW13c: with the camera area right, the raw cluster gas falls back to the survey's own catalogue, and the pass of 16 December does not stand

> **Added 26 December 2026 ([WRD1](../../closure_2026_12_26/WRD1_words_against_their_own_rules/RESULT.md)).** By the letter both words are **NOT EVALUABLE** (31 photons of 3.5 million differ), as told under the table; the title does not say so.

2026-12-22. Criteria cc8e03c85e (alone, first); scripts 84a265529a, before any corrected number was read. Departures: `DEPARTURES.md`. Numbers: `raw13c.out`, `raw13c.json`.
**Adopts nothing, moves no gate word: G13a stays NOT DECIDED.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled; they agree to 0.004 in every cell.

| question | word |
|---|---|
| B. does the raw gas now agree with Chandra / XMM gas where that is known? | **STILL READS HIGH [FRAGILE]**, by 0.053 +- 0.013 dex; it was 0.130 |
| C. does the 16 December pass of the outer heavy cell stand with the corrected gas? | **DOES NOT STAND** on both footings: +3.21 / +3.02 (alt +3.21 / +3.02) against a limit of 2; no stress row changes it |

By the letter both words are NOT EVALUABLE: check KB asked for exact equality and 31 photons of 3.5 million differ (D1).

## The two errors, and what each does (lg, raw gas over known gas; raw gas over the eRASS1 catalogue)
| version | over Chandra / XMM, 11 clusters | over the catalogue, light / middle / heavy |
|---|---|---|
| as on 9 December | +0.130 +- 0.014 | +0.148 / +0.112 / +0.094 |
| camera area right | +0.046 +- 0.014 | +0.064 / +0.030 / +0.012 |
| only photons inside the map | +0.137 +- 0.012 | +0.160 / +0.118 / +0.096 |
| **both** | **+0.053 +- 0.013** | **+0.076 / +0.034 / +0.012** |

- **The area was the big one.** It explains 0.084 of GDC1's 0.130 dex. 45 per cent of the listed photons lay outside the maps, but they matter little for the amount of gas, because most clusters sit well inside a tile.
- **What is left is small and not settled:** 0.053 with the survey's published conversion, 0.019 +- 0.013 with the one its cluster catalogue implies (area x1.17). The median, X-COP's clusters added, and a smaller inner radius each turn the word to ROUTE NOW AGREES.
- **One thing got worse:** X-COP's clusters agreed before (+0.016) and now read 0.068 dex low. So the route is not proven right; it reads high on one set and low on the other.

## The gate cell (Z at h 0.672 / 0.686, canonical, limit 2)
| gas | stars 0.034 (the gate's own) | measured stars |
|---|---|---|
| 16 December, record shear | +1.26 / +1.55 | |
| **corrected, record shear** | **+3.21 / +3.02** | +1.14 / +1.44 |
| corrected, shear calibrated by the KiDS team | +3.74 / +3.42 | +1.79 / +1.93 |
| corrected, slope held at 2.825, calibrated shear | +3.92 / +3.58 | +2.19 / +2.25 |
| corrected and less the remaining 0.053, calibrated shear | | +3.08 / +2.92 |

- Stress rows for the gate's cell (area x0.9, x1.1, x1.17, gas +- 1 sigma, slope held): +2.50 to +4.12. None passes.
- **The 9 December test's own cell** (KiDS-1000): +2.07 / +1.85 becomes +3.96 / +3.63; with stars 0.0615, +1.73 / +1.53 becomes +3.65 / +3.33.
- **With measured stars the cell passes, narrowly with calibrated shear.** It is not the gate's registered cell, and it hangs on the outer slope of the gas and on the remaining 0.053 dex: either change takes it over the line. With record shear an inner cell (G-IN-all) goes over instead.

## The outer slope (post hoc)
The false photons had spoiled the outskirts. The heavy third's slope moves from 2.83 +- 0.65 to 2.00 +- 0.16, and RAW13b's slope control, which failed on 9 December, now passes (2.777 planted comes back 3.25 +- 0.55; 2.0 comes back 2.13 +- 0.20).
The light and middle thirds read 1.12 +- 0.25 and 1.57 +- 0.22. Gas that thins so slowly is hard to believe; a faint leftover light around clusters would look the same. So no weight is put on the slopes, and the slope-held rows are given.

## What it changes in the record
- PRX1 addendum A4 (16 December) rests on the raw gas reading 0.094 dex above the catalogue in the heavy third. Corrected, it reads 0.012 above. A4's gas correction, and the pass built on it, have no support left. The files are not edited here.
- G13a was already NOT DECIDED since 21 December, partly because A4's gas looked 0.13 dex too high. That suspicion is confirmed and its main cause found. Whether G13a should now read FAILS is Carl's decision; JCF1's reason against FAILS (gas, star and calibration errors are not in the row) does not depend on A4.
- JCF1's joint fit wanted eRASS1's gas 0.057 dex above the catalogue and noted that A4 pointed that way. That support shrinks to 0.012 in the heavy third (0.034 and 0.076 in the other two).
- GDC1's calibrated gas, used by MIC1 and LSC1, moves by at most 0.005 dex, because the area drops out of it. Those lanes need no rerun.
- CGL2 (22 December) used the right area and counted only places inside the maps. It is not affected.

## Checks
KA 12 stored profiles rebuilt, difference 0. KB see D1. KC background ring over the inner part at 237 random places 1.0035 +- 0.0076 (before 1.0076 +- 0.0078). KD old settings give GDC1's D +0.1300 and RAW13b's three factors; the 16 December grade comes back, +1.256 / +1.546. KP planted +0.100 returns +0.099 +- 0.004. K2 no gas at random places. MUTATE scatter 0.039 to 0.344.
Not blind: the effect of the area on every gas mass was known in advance and is stated in the criteria. Not repeated by a second code.
