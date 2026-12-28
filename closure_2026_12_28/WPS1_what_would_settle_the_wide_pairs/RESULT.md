# WPS1: what would settle the wide pairs. Sharp pictures, not repeated speeds

2026-12-28. **A forecast on made-up hidden stars, not a test: no frozen rules, no word, one program.** No real pair's speed was read, only distance, separation, brightness, mass and RUWE from WBM20's list. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it.

## Answer
**One sharp infrared picture of every star (adaptive optics on a 5 to 10 m telescope) does most of the work. Repeated speeds alone do little.** This corrects the lanes before, which named repeated speeds along the sight as what is missing (WBM25 to WBM27's follow-up).

Why: Gaia's five and a half years already throw out the companions that circle fast. Those left take decades to centuries, too slow for a few years of speeds, but far enough from their star to be seen.

| follow-up | hidden stars found, of those Gaia lets through | weak pairs still holding one |
|---|---|---|
| none | 0 | 35 % |
| 4 visits in 2 years, 30 m/s | 18 % | 31 % |
| 5 visits in 3 years, 10 m/s | 30 % | 28 % |
| 10 visits in 5 years, 3 m/s | 55 % | 20 % |
| **one sharp infrared picture** | **82 %** | **9 %** |
| picture and 5 visits at 10 m/s | 96 % | 2 % |

Red-light speckle (4 to 8 m) leaves 24 %, a small telescope with adaptive optics 18 %: much weaker.

## How many pairs
Pairs with a pull under a0 ("weak"), G < 15, within 300 pc, each with strong pairs beside it as the yardstick. "To start with" counts the 29 % lost when a companion is found.

| to tell Newton from the law at | canonical, weak + strong to start with | alt |
|---|---|---|
| 3 errors | **590 + 590** (about 2,400 pictures) | 390 + 390 (about 1,600) |
| 5 errors, three strong pairs a weak one | 1,180 + 3,550 (about 9,500) | 780 + 2,340 (about 6,200) |
| on the list | 1,104 + 2,940 | 1,264 + 2,712 |

**Three errors are within reach. Five are just out of reach on canonical:** all the list's pairs give about 4.8. Nearer pairs alone (200 pc, G < 14) hold 312 / 364 weak pairs and fall short of three errors on canonical with one strong pair each.

At 4 minutes a star (a guess, with pointing) three errors cost about 18 / 12 nights, five about 60 / 45.

## Rules an observing plan would need
- **Pick the pairs without looking at how fast they move**, and picture weak and strong pairs alike. Following up fast pairs only would push the answer to Newton.
- Freeze the cuts and the fit before the first picture. These pairs' motions have been read several times; what is new is the pictures, not the motions.
- Add speeds (10 m/s, 3 years) only for what pictures leave.

## What it is worth
- **Take the numbers as the least needed.** For Gaia alone this forecast would give an error near 0.13 to 0.15 with the 3,964 weak pairs of WBM21 A1; the real reading has 0.25 to 0.29. The real pairs hold troubles that are not in here. If the same factor held after cleaning, three to four times as many pairs would be needed, more than the list has. Pictures should shrink that factor, since most of it comes from hidden stars; that is not shown here.
- Hidden stars heavier, lighter, closer or wider than told move the answer by 0.02 or less after a picture in the forecast (up to about 0.05 in the full fits of `mock_bias.out`), by up to 0.09 without.
- With 0.30 or 0.60 companions a star in place of 0.45 the need changes by about 10 to 15 per cent after a picture.
- Assumed: Sun-like stars' orbit sizes, WBM27's weights, a smooth law for the orbits' shapes that may differ between weak and strong pairs, masses good to 6 per cent, one pair in a hundred unexplained, Gaia's error a visit 0.15 mas. Pairs with a hidden star on both sides, chance pairs and the depth the pictures really reach were not modelled in detail.

## Checks
- Twice as many made-up pairs change the needs by under 5 per cent.
- Whole made-up skies (900 weak pairs after pictures): 4 of 6 sets of ten come back right; two were off by 0.18 (3.3 and 3.6 errors by their own scatter, less with the noise the ten share). With the draw's noise taken away, 24 runs come back within 0.06 of the truth (`mock_bias.out`), so that was mostly chance.
- **A fault found on the way:** the first version took false precision from nearly empty cells and asked for two to three times too few pairs. Its numbers were thrown away.

## Files
`wps1.py` (the made-up pairs and the forecast), `count.py`, `run.py` (`run_can.out`, `run_alt.out`), `run2.py` (`run2_*.out`: near = 200 pc and G < 14, far = 300 pc and G < 15), `mock.py` (`mock.out`, `mock_bias.out`).
