# XCS1: at equal starlight, do nearby red galaxies with faster centres shine brighter in X-rays?

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No pull is computed, so the two footings share one word.

**Note, the same day (lane RBC1, `../RBC1_red_blue_closing/CLOSING.md`).** The gas this page looked for may be needed more than KND1 said: among red galaxies the need climbs with central speed faster than the weighed stars do, in two programs and on both footings (power +1.05 +- 0.39, second program +1.38 +- 0.39; fragile, not seen for the loneliest hosts). The words here do not change.

## Answer
**DOES NOT CLIMB [FRAGILE]**, on 140 nearby galaxies, in both programs. In plain words: no climb is shown, and over the whole sample the climb that KND1's gas would ask for is just excluded. **In galaxies as big as KND1's, or with the X-rays of ordinary stars taken off, the needed climb is still allowed.** So this gives the law no support here, and it does not rule the gas out.

c is the steepness of X-ray light with central speed at equal starlight. Line: c = 3.8, what a mere doubling of the gas from 150 to 216 km/s asks for if light goes as gas squared.

| sample | c, this program | c, blind program | word |
|---|---|---|---|
| first 46 galaxies (frozen criteria) | 0.35 +- 2.30 | 0.7 +- 2.1 | CANNOT TELL, both; no row changes it |
| **140 galaxies (amendment A1)** | **1.31 +- 1.19** | **1.35 +- 0.98** | **DOES NOT CLIMB, both; FRAGILE** |
| the 94 not in the first 46 | 1.05 +- 1.23 | 1.1 +- 1.0 | same |

## How fragile
- **The word only just holds.** The upper edge is 3.69 against 3.80; with other random draws it is 3.72, 3.89 and 3.68. The blind program has 3.31.
- c is above 0 with 92 per cent probability (blind program), so the frozen word says too much: a small climb is likely, just not shown.

| row | this program | blind |
|---|---|---|
| ATLAS3D speeds only | 0.91 +- 1.05 same | 0.9 +- 1.0 same |
| near infrared starlight, better distances | 0.54 +- 1.45 same | 0.6 +- 1.1 same |
| detections only | 1.06 +- 1.31 same | 1.1 +- 1.2 same |
| a term in distance | 0.86 +- 1.06 same | 0.9 +- 0.9 same |
| brightest X-ray sources left out | 1.70 +- 1.04 same | 1.75 +- 0.90 same |
| Virgo cluster left out | 2.01 +- 1.57 CANNOT TELL | 2.0 +- 1.2 CANNOT TELL |
| X-rays of ordinary stars taken off | 2.24 +- 1.68 CANNOT TELL | 2.6 +- 1.5 CANNOT TELL |
| type -3 and earlier | 2.04 +- 1.63 CANNOT TELL | 2.1 +- 1.3 CANNOT TELL |
| **log L_B above 10** | 3.40 +- 1.78 CANNOT TELL | 3.5 +- 1.3 CLIMBS AS NEEDED |
| SDSS speeds only | 1.67 +- 2.50 CANNOT TELL | 2.2 +- 2.2 CANNOT TELL |
| without NGC 5273 | 1.84 +- 1.20 CANNOT TELL | 1.9 +- 1.0 CANNOT TELL |

## Post hoc (`xcs1_after.py`, `xcs1_wide_after.py`; set no word)
- Small galaxies pull c down: below log L_B 10 it is 0.49 +- 1.31, with 11 of 56 detected. From 10 up it is 3.38 +- 1.74, and at KND1's star masses (log L_B 10.1 to 10.8, n 56) 3.39 +- 1.70. Cut by near infrared light instead (n 23), 1.08 +- 2.39.
- Gas fitted beside the X-rays of ordinary stars: c 4.0 to 4.5 +- 2.2. It allows the need and allows no climb at 2 errors.
- KND1's middle and top thirds, taken at their best values, ask for c = 6.6. The whole sample excludes that; the bigger galaxies are 1.8 errors below it. **After the correction of KND1's star masses (lane MSS1, same day) they ask for 8.7, after all repairs (lane MSS2) for about 8;** the bigger galaxies are then 3.1 errors below. The frozen line, 3.8 for a mere doubling, and the word do not change.
- NGC 5273 and NGC 3998, two of the three galaxies that move c most, are remembered as having active nuclei (not checked), so their X-rays may not be gas.

## Checks
46 galaxies: planted c = 0, 3.8, 6.6 come back within 0.25, errors (times 1.2, DEPARTURES D1) cover 0.59 to 0.74; whole table's steepness with starlight 2.07; one shuffle check was wrong as worded and is corrected (D2). At the real scatter of 0.75 dex that sample was too weak. 140 galaxies: planted c come back within 0.13, errors cover 0.69 to 0.78, the fitting word is given 98, 90 and 100 times of 100; shuffle +0.086 +- 0.066.

## Limits
- Pointed X-ray light comes from the inner tens of kpc. KND1's gas would lie out to 200 kpc and more. This tests the direction, not the amount.
- The line rests on light going as gas squared; temperature and how closely the gas is packed matter too.
- Two frozen words promise more than their rules test: CLIMBS AS NEEDED only asks that the needed climb is not excluded, DOES NOT CLIMB only that a climb is not shown.
- From memory, published work finds a climb of X-ray gas light with central speed in big galaxies. Not checked here.
- More galaxies of this kind would help slowly: single galaxies scatter by a factor of 6 about the trend. Gas masses measured far out would test the need itself.

Odds written beforehand for A1: DOES NOT CLIMB 0.10. Files: `FROZEN_CRITERIA.md`, `AMENDMENT_A1.md`, `DEPARTURES.md`, programs and outputs, `blind_repeat/`.

Termination line: XCS1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
