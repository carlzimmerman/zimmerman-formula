# OMW1 result: form B's Milky Way fits at 8 to 11 kpc and from 30 to 220 kpc, and misses a step near 12 kpc

> **Added 26 December 2026 ([WRD1](../../closure_2026_12_26/WRD1_words_against_their_own_rules/RESULT.md)).** The title gives no word. The frozen one is **BREAKS, FRAGILE**, on both footings (table below).

22 December 2026. Rules: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), [AMENDMENT_A1.md](AMENDMENT_A1.md). What went differently: [DEPARTURES.md](DEPARTURES.md). Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**Added later the same day:** [OST1](../OST1_ordinary_step/RESULT.md) measured the same step in 44 other galaxies. Theirs are about as large, and with their spread on the disc rows both footings read ONE FIELD FITS. The frozen words below stay as they are.

Thirty numbers from ten measurements, 8 to 222 kpc, against one form B field with nothing free but the star mass inside its measured range.

## By the frozen rules

| | canonical | alt |
|---|---|---|
| **word** | **BREAKS** (FRAGILE) | **BREAKS** (FRAGILE) |
| unchanged law, chi^2 for 30 | 78.7 (p 3e-6), DOES NOT FIT | 61.0 (p 0.0007), DOES NOT FIT |
| level at 30 kpc, with the star mass free to move | +12.8 +- 3.4 per cent, BREAKS | +8.1 +- 3.3 per cent, LEANS |
| shape (slope of measured over model) | +0.020 +- 0.018, HOLDS | +0.013 +- 0.017, HOLDS |
| against an ordinary halo with two free numbers (36.7, p 0.12) | WORSE by 38 | WORSE by 20 |
| independent repeat, own program | BREAKS, 79.7 | BREAKS, 60.9 |

The word is FRAGILE through the 17 disc rings on canonical, and through the rings, the 20 kpc Cepheids and three choices about errors on alt.

## Where it breaks

Measured speed over form B's speed, census star mass, nothing fitted ([table](omw1_posthoc.out)):

| distance | canonical | alt |
|---|---|---|
| 8.5 to 10.5 kpc | 0.99 to 1.02 | 0.97 to 0.99 |
| 12.5 to 20 kpc | 1.05 to 1.09 | 1.01 to 1.05 |
| 30 to 80 kpc | 0.95 to 1.12, middle 1.06 | 0.91 to 1.07, middle 1.02 |
| 90 and 222 kpc | 0.87 and 0.91 | 0.83 and 0.90 |

Taken apart after the fit (post hoc, no word rests on it):

| rows used | canonical | alt | a0 those rows ask for (1e-10) |
|---|---|---|---|
| 30 to 220 kpc | p 0.43 | p 0.47 | 0.98 (0.84 to 1.15) |
| 8 to 11 kpc and 30 to 220 | **p 0.77** | **p 0.79** | 0.98 (0.85 to 1.14) |
| 12 to 20 kpc and 30 to 220 | p 0.36, star mass x 1.20 (two errors up) | p 0.57, star mass x 1.10 | 1.13 (1.00 to 1.28) |
| the disc alone, 8 to 20 kpc | p 2e-7 | p 0.0002 | 2.0 (1.8 to 2.3) |

So the halo is not the trouble, and neither is the join between disc and halo. The trouble is one step in the disc: against form B the stars go 13.6 (canonical) / 12.7 (alt) +- 1.6 km/s faster beyond 12 kpc than inside 11 kpc.
The far halo asks for an a0 between the two footings (0.936 and 1.13) and does not choose.

## How sure

- **The numbers: sure.** The repeat got the same words, chi^2 within 1, and the same errors.
- **"BREAKS": not solid.** It treats the streaming of neighbouring rings as unrelated. If arms push neighbouring rings together (over 2 kpc, sized by the same rule, 3.4 km/s), alt FITS (p 0.12) and canonical is STRAINED (p 0.02). At 4.5 and 6 km/s alt FITS and canonical stays STRAINED on its level. The repeat found this first, my program agrees.
- **Canonical is at least strained:** no choice of ring errors tried by either program gave it ONE FIELD FITS. Its level is 5 to 11 per cent low in every row but one from 12 to 80 kpc.
- One mistake on purpose did not bite: a0 doubled fits better, not worse (by 28 / 4), because the star mass falls to 0.77 / 0.68. The disc rows pull toward a larger a0 and lighter stars. That is the step again, seen through a smooth law.

## What would mend it

- **Nothing smooth that the record allows:** an outside pull 0, more round gas 0, an end to the cold cloud 2 (at about 166 kpc). A free a0 gains 29 / 13 but wants 1.6e-10, outside both footings.
- **A ring of further ordinary matter near 11.5 kpc** (post hoc): 0.75 +- 0.10 (canonical) / 0.60 +- 0.10 (alt) e10 Msun gives p 0.77 / 0.72. The ordinary halo wants the same ring, 0.73 +- 0.17e10, and with it the two are level (21.4 / 22.3 against 17.4 with two more free numbers). So the step belongs to the disc, not to the law. Whether that matter is there is tested in [RNG1](../RNG1_is_there_a_ring/RESULT.md): CONTESTED.
- **A longer stellar disc** (3 to 3.5 kpc in place of 2.5, local column kept) gains most of it too (chi^2 41 / 35) but needs stars 1.3 / 1.2 times the census, above the measured range.
- **Moving stars:** arms, the bar, the warp or the Magellanic Cloud's pass. Tested on simulated galaxies in another lane (KTG1), not here.

## Limits

Post hoc looks are labelled as such. The adopted round reading (RM-v) holds more than "the round law's cloud plus the discs"; with that plainer reading (RM-phi) and the discs' pull worked out directly the words are the same (73 / 58). The halo methods disagree by more than their errors, so 4.8 per cent was added to each. The Sagittarius row fits every reasonable curve and says little.

Files: `omw1.py`, `omw1_fit.py`, `omw1_sag.py`, `omw1_posthoc.py`, `omw1_posthoc2.py` with their `.out` and `.json`; the repeat in [BLIND](BLIND/).
