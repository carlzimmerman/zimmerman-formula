# MIC1: DOES NOT CLOSE [FRAGILE], and eFEDS groups STILL FAIL at both masses. With measured stars and gas calibrated on pointed clusters, form B's unchanged cluster rule passes 14 of 15 KiDS-Legacy keys but misses the card key (G-OUT-M3 +2.75 / +2.69, line 2) and sits 0.187 +- 0.028 dex below the independent HSC shear

Criteria: `FROZEN_CRITERIA.md`, committed alone as b832a2fdfc before any script. Not blind (disclosed there). No rule of the theory
was changed. Changes no gate word, adopts nothing. kappa = 1/2, 5.41 and L* FITTED. Footings agree to all printed digits.

## Result
| stars | gas | KiDS-Legacy G-OUT-M3 (h 0.672 / 0.686) | Legacy keys over 2 | HSC outer level, dex | headline |
|---|---|---|---|---|---|
| **measured** | **calibrated (GDC1), main** | **+2.75 / +2.69** | G-OUT-M3 | **+0.187 +- 0.028** | **DOES NOT CLOSE** |
| measured | catalogue | +1.80 / +1.96 | **none** | +0.152 | PARTLY |
| measured | A4 raw route | -0.49 / +0.21 | G-IN-all, G-IN-Mall | +0.062 | PARTLY |
| record 0.034 | A4 raw route (G13a as it stands) | +1.26 / +1.55 | none | +0.128 | PARTLY |
| record 0.034 | catalogue | +3.66 / +3.38 | 3 | +0.239 | DOES NOT CLOSE |
| record 0.034 | calibrated (GDC1) | +4.64 / +4.13 | 6 | +0.284 | DOES NOT CLOSE |

- **No cell passes both KiDS-Legacy and HSC.** FRAGILE: catalogue gas, A4 gas and a heavier star mix (x1.5, x1.78) each give PARTLY.
- LoCuSS, CCCP, CLASH, XXL, SPT and X-COP pass with measured stars (SBC1, not re-run). eFEDS fails at 2e14 and 5e13.
- **KiDS-Legacy's card gate passes without A4**: measured stars and the plain catalogue gas pass all 15 keys. It is close to the
  line, it was found after the numbers were known, KiDS-1000 fails the same cell (+2.61 / +2.37), and the measured star count is
  not a registered cell. Using it needs a dated decision by Carl.
- KiDS heavy clusters and HSC differ by 0.08 +- 0.04 dex (1.9 sigma) in every cell, so part of the split is between the surveys.
- LCDM with the halo set by the same baryons misses HSC too: +0.138 with catalogue gas, +0.171 with calibrated gas. LCDM escapes by
  letting clusters lose gas. Form B's rule ties the cold share to the gas that stayed, so it cannot.

## Checks
KA1 and KA2 0.0000, KA3 0.012 (line 0.03), KA4 0.0003 (line 0.001): all PASS. MUTATE (stars x10): G-OUT-M3 moves -18.6, HSC -0.48 dex: BITES.

## Departures
- Three cells beyond the frozen list (record stars with each gas) and two KiDS-1000 cells are printed for context. They set no word.
- "ARF x1.1" uses A4's own ARF factor with D unchanged. Applied to both sides the change cancels to 0.001 dex.
- No Lean certificate: the lane is a measurement.

## Replay
`mic1_kids.py k/7` (k = 0..6), `mic1_hsc.py`, `mic1_read.py`.
