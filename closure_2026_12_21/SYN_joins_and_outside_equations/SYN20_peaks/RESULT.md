# SYN20 RESULT: the galaxy law once per peak of the matter. It holds at rest everywhere it was tried except one line, the star clusters

| | canonical | alt |
|---|---|---|
| **Word by the frozen rules** | **FAILS AT: star clusters (P6)** | **FAILS AT: star clusters (P6)** |
| the one row missed: least size cut L the clusters allow, line 90 pc | 100.5 pc | 107.1 pc |

2026-12-22. Information only; adopts nothing; moves no gate word. Rules `../FROZEN_CRITERIA_SYN20.md` (0e19d368fd, alone, first); programs committed before any measured number (3cc0e0a48b). kappa = 1/2, 5.41 and L* FITTED.
Footings graded apart, never pooled. Blind repeat (`repeat/`): agrees on every row it did.

## In plain words

Form B's rules read a galaxy as one round object and know no pull from outside. SYN18 showed that an action cannot copy this by sorting pulls into sizes: it must know what an object is.
Here is one that does. Blur the matter to every size, find the peaks, and let the law act once for each peak. A lone galaxy is one peak at every size. Two galaxies are two peaks until the blur joins them. A flat layer has none.

**What comes out by itself:** no pull from outside, forces that balance, the right pull between two bodies, and small ripples on an even medium that feel nothing at first order. At the Sun the pull toward the disc is no longer too strong.

**What fails:** the three outer star clusters move so slowly that the law must be off inside them up to a blur of 100 to 107 pc. The line was 90.

**What was not expected:** the law's own pull in real discs fits SPARC better than the round relation does. No equation that comes from an action had done that (SHO39 tried about 440). It was looked at after the frozen rows, so it decides nothing here. Asked of 616 fresh galaxies (SYN21) it repeats by the frozen words, fragile and weak.

## The law

U_extra = - Int_{s >= L^2} ds Sum over peaks p of  G rho_s(p)^2 s^(3/2) E(u) D,  u = G rho_s(p) sqrt(s)/a0,  D = det(-s Hess rho_s / rho_s) at the peak.

rho_s = matter blurred by a Gaussian of variance s. E is not chosen: one point mass must give g^2/(a0 + g) = g_N at every distance, and that fixes it. D is 1 for a lone body and 0 for a sheet, a thread, or a peak about to merge.
**By hand:** the Gaussian, the first power of D, the cut L. The first power is the smallest whole one for which small ripples feel no first-order force. No number was fitted to discs.

## Row by row

| row | canonical | alt |
|---|---|---|
| P1 one mass gives the law | PASS, 1.1e-9 | the same |
| P2 a neighbour at 10, 30, 100 radii changes a body's own extra pull by at most | PASS: 30, 5.0, 0.6 per cent; falls as distance^-1.65 or faster | the same |
| P3 two bodies, low pulls | PASS, within 0.08 per cent | the same |
| P4 rotation curves, G10a's grader | PASS: rms 0.0528, line 0.0660 (round relation 0.0543, the action's own field 0.0563) | PASS: 0.0506, line 0.0658 (0.0537, 0.0558) |
| P5 pull toward the plane at the Sun, 66.4 +- 2.2 | PASS on the heaviest census row: 62.6, 1.7 errors too weak. The other three: 41.8, 48.0, 57.6 | PASS: 63.7, 1.2 errors; others 42.5, 48.9, 58.5 |
| **P6 star clusters** | **FAIL: L at least 100.5 pc** (54 without Pal 14; 59 and 71 with other priors) | **FAIL: 107.1 pc** (58; 64 and 76) |
| P7 dwarfs at that L | PASS: no class worse than form B's rules; three classes still move faster than forecast, as before | PASS; two classes |
| P8 planets at that L | PASS: 1.2e-29 s^-2, line 5.2e-27 | PASS, the same |
| P9 clouds in our own disc | CANNOT TELL: the disc around a cloud hides its peak, median extra pull 1 per cent | CANNOT TELL |
| P10 small ripples | PASS: energy goes as ripple^2.95 | the same |

Controls: the altered law (deep end times 2/3) fails P1 and P3; the law read at one point fails P2 (20 to 90 per cent at every distance, for a neighbour's pull as strong as the body's own or ten times that); the pull is the slope of the energy for an added speck, a ring in a disc and a ring above it, to 2e-5.

## How much the missed row weighs

- **As frozen it is a miss, on both footings.** Pal 14 alone carries it.
- The line of 90 pc comes from lane A20: one small galaxy, IC 10, for a cut of another shape. For this law a cut of 100 to 107 pc does not change the grade of any galaxy set (rms 0.0528 / 0.0506 with and without, `syn20_gate_with_cut.out`),
  nor the inner slope of a small galaxy whose matter is 0.5 kpc wide (`syn20_core.out`), and the dwarfs pass at that L. So no measurement in the record was found that forbids L = 107 pc for this law. That is a remark after the fact; the word above stands.
- The sibling law PKW passes the same row at 84.4 / 89.5 pc by its own cut (PKW3).

## The disc pull (after the fact, decides nothing)

SHO39's judge, SPARC, 2 ln L against the round relation, a0 free. "Size" = strength of this law's disc effect left free: 0 = round relation, 1 = this law.

| set | gain | without its best three | size |
|---|---|---|---|
| A half, clean, 56 galaxies | +25.5 = 2.3 errors | +13.6 | +0.94 +- 0.17 |
| B half, clean, 55 | +37.8 = 2.3 | +17.4 | +1.52 +- 0.34 |
| **A and B, clean, 111** | **+63.4 = 3.2** (canonical +55.4, alt +62.5) | +42.7 | **+1.17 +- 0.18** |
| A and B, second noise model | +40.8 = 2.7 | +25.1 | +1.14 +- 0.21 |
| no stated beam, clean, 39 | +5.9 = 0.5 | -7.7 | +0.62 +- 0.27 |
| blind repeat, A and B, clean | +49.3 = 2.7 | +29.0 | +1.11 +- 0.21 |

- Over the action's own field the gain is +153 = 3.1 errors (blind repeat +139 = 2.7).
- The law is 1 to 3 per cent slower than the round relation inside half a disc length, about 1 per cent at one length, and 1 to 2 per cent beyond three. The settling rule of SHO39, with one fitted number and no action, gains the same (+63.6).
- **Against reading too much into it:** these galaxies have been searched many times; the star and gas models are good to a few per cent, the size of the effect itself; the two programs differ by 14 in 2 ln L with the same law, from their gas and star models.
- It is each galaxy's own predicted shape that fits, not an average shape: own part +1.15 +- 0.18, and +0.04 (spread 0.22) when dealt to the wrong galaxies (`syn20_own.out`). With SHO39's settling rule beside it, both sizes free, the fit takes +0.41 +- 0.36 of this law and +1.54 +- 0.57 of the settling rule (`syn20_rival.out`).
- Fresh galaxies (SYN21): REPEATS [FRAGILE], weak.
- Power 0 (every peak counts fully, D left out) loses by 174. So the weight D matters to the data.

## Limits

- At rest only. Nothing here says that peaks behave well in time, in moving bodies, or that the law can be made relativistic.
- **A fault in the energy:** where the blurred matter has a whole ring of equal maxima, a speck breaks the ring and the energy has no ordinary slope. Such rings are set to zero. Real galaxies are lumpy, so this needs care before the law is called a theory.
- Real discs have many small peaks (clouds, arms). Only single clouds were tried (P9).
- With ordinary matter alone it will fail the lenses, as the galaxy law itself does; not run. Clusters of galaxies and early growth were not run.
- P5 passes only with the heaviest matter census. With that same matter the Sun's speed comes out at 205 / 210 km/s, below the measured value near 227; the round relation has the same trouble (206 / 212).
- The law was written knowing that the round relation does well in discs and that a flat layer must not feel a law of its own.
- "Not found" is all that is claimed about earlier work: a few web searches gave no gravity law of this kind. The tools (peaks of blurred images, their determinant) are standard in image analysis.

Files: `syn20_lib.py` (the law), `syn20_two.py`, `syn20_discs.py`, `syn20_small.py`, `syn20_after.py`, `syn20_core.py` with their `.out`; `syn20_floors.json`; `DEPARTURES.md`; `repeat/`.
