# LPG1 result: loneliest discs with gas predicted from light

2026-12-24. TEST lane, frozen page committed alone (6e225ac14c) before any speed was read. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled.

## Word, both footings
**CANNOT TELL, FRAGILE.** Twice as many fresh hosts as CGS1 had, but the error came out at 0.035, larger than the 0.02 expected, and the rivals lie only 0.04 apart.

| slope of companions' log speed on predicted gas share, equal ordinary mass | value |
|---|---|
| **hosts with nothing big within 1,000 kpc (6,138 hosts, 7,828 companions)** | **-0.020 +- 0.035** |
| the law should read, both footings | +0.024 +- 0.014, miss -1.2 |
| halos by star mass: lensing / Moster / Behroozi | -0.016 / -0.020 / -0.018 +- 0.012, miss -0.1 / 0.0 / 0.0 |
| calm-charge form, eta 2 | +0.003 +- 0.012, miss -0.6 |
| same fresh hosts, nearest big one at 300 to 1,000 kpc (11,919 hosts) | -0.261 +- 0.039, far below every model |

## Rows (law's miss, lensing halos' miss)
| row | b | law | halos |
|---|---|---|---|
| lone out to 500 kpc | -0.103 +- 0.032 | -3.6 | -2.5 |
| lone out to 1,500 kpc | -0.012 +- 0.035 | -0.9 | +0.2 |
| inside colour steps, atlas hosts | +0.078 +- 0.058 | +1.0 | +1.8 |
| atlas hosts only (colour, size, stars per area) | +0.023 +- 0.046 | +0.1 | +0.9 |
| DESI-only hosts (colour alone), **changes the word to THERE** | -0.111 +- 0.066 | -2.0 | -1.5 |
| stars of blue discs lighter, red heavier | +0.017 +- 0.045 | -0.1 | +0.7 |
| no correction for not being seen in hydrogen | -0.043 +- 0.047 | -1.4 | -0.3 |
| outside the hydrogen surveys' sky | -0.063 +- 0.114 | -0.8 | -0.4 |
| companions within 700 km/s | -0.020 +- 0.034 | -1.2 | -0.1 |
| hosts below 21,000 km/s | -0.010 +- 0.051 | -0.6 | +0.2 |
| neighbours count as big from 0.8 dex below | +0.023 +- 0.033 | 0.0 | +1.2 |

## What it means for the puzzle
- CGS1's first doubt stands. The fresh loneliest discs neither show the trend nor rule it out.
- **Neighbours do make a trend of their own when gas share is told from light.** With a big galaxy at 300 to 1,000 kpc the slope is ten times what any halo or the law gives. The likely reason, not tested here: red, gas-poor discs live nearer to groups, and the group's fast members are counted as companions. That would be place, not the disc's own pull. So "lone out to 500 kpc" is not lone enough for hosts chosen by light.
- This lane explains none of the -0.06: it is a test of the trend, not a cause for it.

- **Added 2026-12-25 ([NCZ1](../../closure_2026_12_25/NCZ1_are_the_neighbours_companions_counted/RESULT.md)):** the likely reason named above was tested. With the neighbours' zones taken out the slope is -0.179 +- 0.048, with the same zones turned through the host -0.183 +- 0.044. The excess stays, so that reason is not borne out; the cause is open.

## Shown after the word, not frozen, no vote (lpg1_after)
CGS1's kind of host (measured hydrogen, lone to 500 kpc, blue discs of the atlas, 3,214 hosts) with gas share split in two: the part light tells gives -0.039 +- 0.056, the part light does NOT tell gives -0.131 +- 0.056 (the law about 0.00 and +0.01, lensing halos -0.10 and -0.07). At 1,000 kpc: -0.049 +- 0.060 and -0.093 +- 0.082. Colour, size and mass are held fixed in the second part, so a star-mass error that goes with colour cannot make it. It is 2.4 errors from the law, on hosts CGS1 already used: a pointer for CGS1's second doubt, not a result.

## Attack
- **Not blind:** RBS1 already showed companions of blue lone galaxies to be slower. Colour carries star-mass errors: 0.10 dex of tilt moves b by +0.037, as much as the rivals differ.
- The colour-step reading, the one safest from that, goes the other way (+0.078) but is only 1.0 from the law and 1.8 from the halos.
- Atlas hosts and DESI-only hosts differ by 0.13 +- 0.08. The DESI-only prediction is weak (correlation 0.36 with true gas) and was trained on discs big enough for the atlas.
- Planted skies scatter by 0.024 to 0.028, the real error is 0.035: the real sky is lumpier than the made-up one, so the forecast power was too rosy.
- Held-out discs: slope of true on predicted x 1.00 (atlas) and 0.92 (DESI-only), so the prediction itself is sound; its narrow spread (0.21 against 0.34 dex) is what costs power.
- Checks before the reading all passed (planted law, planted halos, planted -0.06), with 16 skies each.
- One program only, no blind second one.

## What would settle it
More MEASURED hydrogen round lone discs, not more predicted gas: even with a perfect law the predicted share leaves the rivals 0.04 apart, so a 3-error answer needs an error near 0.01, about ten times this list. The split above, done with a frozen page on all of CGS1's hosts in both programs, is the cheaper next step for the star-mass doubt.

Files: `FROZEN_CRITERIA.md`, `lpg1_lib.py`, `lpg1_gas`, `lpg1_gas2`, `lpg1.py` (forecast, checks, word, rows), `lpg1_after`; stores in `_external_data/lpg1/`.

LPG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
