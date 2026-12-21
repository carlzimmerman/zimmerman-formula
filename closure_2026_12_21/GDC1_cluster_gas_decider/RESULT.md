# GDC1: RAW ROUTE READS HIGH. On 11 clusters with published Chandra / XMM gas, the raw eRASS1 photon route behind addendum A4 returns 0.130 +- 0.014 dex too much gas. That is the size of the correction A4 applies, so the gas behind G13a's present PASS is not supported by clusters whose gas is known independently

Criteria: `FROZEN_CRITERIA.md`, committed alone as b832a2fdfc before any script. Not blind (disclosed there). X-ray data only.
Departures: `DEPARTURES.md`. Changes no gate word, adopts nothing. kappa = 1/2, 5.41 and L* FITTED.

## Result
| comparison, lg ratio | value | n |
|---|---|---|
| **raw route / published gas (D, sets the word)** | **+0.130 +- 0.014** (median +0.114 +- 0.023) | 11 |
| the same with X-COP's clusters added | +0.109 +- 0.018 | 14 |
| eRASS1 catalogue / published gas, same clusters | +0.017 +- 0.032 | 9 |
| raw route / catalogue, same clusters | +0.124 +- 0.032 | 9 |
| raw route / catalogue, KiDS lensing clusters (RAW13b) | +0.144 / +0.114 / +0.094, light / middle / heavy | 323 |

- The word holds under all twelve sweeps, with X-COP added, with the median, and with any one cluster dropped.
- The catalogue agrees with the pointed gas, as GS4 found (+0.005 +- 0.017). The raw route exceeds the catalogue by about the
  same amount on clusters with known gas as on the lensing clusters. The simplest reading is that the excess belongs to the
  route, not to gas the catalogue missed.
- Handed to MIC1: lg F_cal = +0.018 / -0.018 / -0.036 (light / middle / heavy), +- 0.014, in place of A4's +0.148 / +0.112 / +0.094.

## Checks
- KA PASS: RAW13b's stored tercile factors come back exactly (+0.144 / +0.114 / +0.094).
- KP PASS: a +0.100 plant on 20 random positions returns +0.100 +- 0.007.
- **MUTATE missed its frozen line** (rms x1.9, line x2), because one cluster with no exposure sets the rms. Without it x7.8. See
  `DEPARTURES.md`.

## Post hoc (sets no word)
- Heavy clusters only (published gas above 1.73e13): +0.126 +- 0.015 (n 6). Annuli inside R500 only: +0.127 +- 0.015. So the
  excess is not an outskirts effect and not a light-cluster effect.
- Raw / eFEDS deep gas on 33 faint clusters: median +0.158 +- 0.021, the same direction.

## What stays open
- **X-COP does not show the excess**: +0.016 against X-COP's own gas, with either gas shape. So the offset is not one number for
  every cluster, and its cause is not found. Candidates not tested: scattered light from bright cores, blended point sources.
- 11 clusters, several with few counts. The published masses come from five papers with their own calibrations.

## Replay
`gdc1_extract.py --shard=k/6` (raw events on disk), `gdc1_fit.py ka k/5 | PX | E | H`, `gdc1_read.py`, `gdc1_annuli.py`, `gdc1_posthoc.py`.
