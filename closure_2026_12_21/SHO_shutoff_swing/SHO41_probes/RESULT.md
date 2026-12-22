# SHO41 result: two disc laws on 616 rotation curves outside SPARC (2026-12-22)

**Neither law was confirmed.** Both fits agree on one thing: the theory's own disc field at full strength is not in these curves.
The rest is open. The frozen fit rejects the simple round relation too, by 2.6 errors; a second, separately written fit finds it good enough. The settling rule is neither supported nor excluded.

The words, by the frozen rules (size 0 = round relation, 1 = that law at full strength):
- Q1, size of the action's own disc field: -1.00 +- 0.31 (galaxies) +- 0.23 (models): NEITHER, FRAGILE
- Q2, size of the settling rule: -0.73 +- 0.58 (galaxies) +- 0.38 (models): DOES NOT REPEAT, FRAGILE
- **Both carry NOT REPEATED.** The second fit's words are LIKE THE ROUND RELATION and NOT DECIDED.

Information only. No gate word moves. kappa = 1/2 and the rule's 0.02 stay FITTED, and nothing here bears on kappa. Footings (canonical / alt) are never pooled.
Rules: `FROZEN_CRITERIA.md`, committed alone in 8784d2619e (on the public branch 9e41e9ff86) before the one run. Data: PROBES I, https://arxiv.org/abs/2209.09912, doi 10.5281/zenodo.10456320 (CC BY 4.0).

## 1. The two fits
Errors here are the galaxies' own; "so many errors away" below adds the models' 0.23 (A) or 0.38 (B) in square, unless said otherwise.

| 663 locked galaxies, a0 free | first fit, 616 usable | second fit (`I1_independent/`), 598 usable |
|---|---|---|
| A, the action's own disc field | -1.00 +- 0.31 | -0.37 +- 0.31 |
| B, the settling rule | -0.73 +- 0.58 | +0.28 +- 0.40 |
| A on canonical / alt a0 | -0.69 +- 0.24 / -0.40 +- 0.22 | -0.70 +- 0.20 / -0.42 +- 0.19 (from the curvature) |
| B on canonical / alt a0 | -0.72 +- 0.60 / -0.25 +- 0.44 | -0.22 +- 0.37 / +0.07 +- 0.30 (from the curvature) |

**FRAGILE:** on alt a0 the word for A becomes LIKE THE ROUND RELATION, on canonical a0 it stays NEITHER. With measured gas only (270 galaxies) A becomes LIKE THE ROUND RELATION and B NOT DECIDED.

**Why the fits differ.** Three choices of the first fit make most of it. Without all three it reads A -0.61 +- 0.33 and B +0.29 +- 0.41 (`s41_choices.out`):
- **Distances.** Published flow distances rest on a Hubble constant near 75; the scripts move them to 67.4, the value behind both footings. The scripts were committed before the run, but **the rules do not mention this step**. Without it A is -0.67 +- 0.31 and its word would be LIKE THE ROUND RELATION.
- **The ripple factor**, meant for narrow features of the law, also bends smooth inner curves by 2 to 3 per cent. The data ask for it (24 to 32 in -2 ln L), but it is really a freedom of the inner shape. Held at 1 it moves B to +0.07 +- 0.39.
- **The noise**, tied over two disc lengths. With one length A is -0.82 +- 0.32.

## 2. What both fits share: not the action's own field at full strength
- With one set of star numbers for all galaxies A = 1 is 5.2 errors away in the first fit and 3.6 in the second.
- In 37 of the first fit's 39 different versions A = 1 is more than two errors away. The other two are the barred galaxies (115) and those with strong pull (235), which cannot tell.
- At full strength it fits worse than the round relation by 35.5 in -2 ln L; 368 of 616 galaxies prefer the round relation.
- **It is less firm once the stars may differ between groups of galaxies** (section 3): 2.0 to 3.5 errors in the first fit, 1.9 to 2.4 in the second. So: disfavoured, not excluded.
- Printed beside, deciding nothing: a truly round cloud with the law's mass does as well as the round relation (+7.7 = 1.5 errors as frozen, -3.1 with separate stars). Nothing here asks for an extra pull that is flat like the disc.

## 3. What is open: where the curves do sit
In the first fit the round relation is 2.6 errors away, and more than two in 26 of the 39 versions. In the second it is 1.0 error away.
A likely reason was looked at after the run, so it decides nothing: the fits gave all galaxies **one set** of numbers for stars and gas, and the sample is not that uniform (`s41_after.out`, `s41_choices.out`, `I1_independent/I1_halves.out`).

| own common numbers for each group (first fit 7 more per extra group, second fit 6) | first fit: gain in -2 ln L; mean A; mean B | second fit |
|---|---|---|
| weak against strong pull, cut at 1.45e-10 m/s^2 | 49; **+0.03 +- 0.30**; +0.63 +- 0.42 | 40; **+0.24 +- 0.33**; +1.01 +- 0.42 |
| the same, cut at the median | | 12; -0.11; +0.68 |
| short against long discs | 59; -0.76 +- 0.29; -0.42 +- 0.61 | 109; -0.34; -0.08 |
| survey | 64; -0.92 +- 0.30; -0.54 +- 0.62 | |
| tilt | 43; -0.79 +- 0.29; -0.30 +- 0.48 | 14; -0.36; +0.33 |
| typed as barred or not | 24; -0.83 +- 0.27; -0.28 +- 0.52 | |
| disc length and pull, four groups | 100; -0.06 +- 0.29; +0.28 +- 0.45 | 128; +0.09; +0.47 |
| random halves | 2 (-4 to +9) | 7 (at most 17) |

- **One set is wrong, but which difference between the galaxies is the real one is not known.** Disc length and survey improve the fits more than pull does. Only the split by pull moves the sizes, because the laws differ most where the pull is weak. Its cut is a lucky one: at the median the second fit gains no more than chance halves can.
- The rules had one such number among the rows printed beside, an own star gradient for weak-pull galaxies. It improves the fit by 26 and gives A -0.29 +- 0.31, B +0.26 +- 0.45.
- Simulated curves show how much it matters. If weak-pull galaxies have the star numbers found here and **the round relation is true**, the first fit returns A = -0.75 (spread 0.22) and the second -0.44 (0.22): close to the -1.00 and -0.37 found. If **the action's field is true** they return -0.02 (0.21) and +0.28 (0.21): the values found lie 4.7 and 3.1 spreads lower.
- The central values of the main versions run from about -1.0 to +0.3 for A. "Like the round relation" is the likeliest reading, not a finding.

## 4. The settling rule: these curves cannot measure it
- As frozen it falls behind the round relation by 11.0 = 2.4 errors of the galaxies' scatter, and is ahead of the action's field by 24.5 = 3.9.
- **But the word DOES NOT REPEAT would come out even if the rule were true:** with stars that differ as above, simulated curves that obey it return B = -0.49 (spread 0.56), close to the -0.73 found. The power was low from the start (one chance in three).
- The central values of the main versions run from -0.7 to +1.0. With separate stars the rule is between 3 behind and 6 ahead of the round relation in the first fit and 8 to 10 ahead in the second. No single value should be quoted for or against it.
- Its twin with a switch at a fixed 2 kpc, which has nothing to do with settling, does better in both versions of the first fit where it was run (+11.5 as frozen, +12.4 with separate stars).
- It has no action, so FITS, NOT A THEORY would be its ceiling anyway.

## 5. What it means
- **SHO39's hint did not show again.** Its 43 sharpest SPARC curves leaned to the action's field (+0.88 +- 0.35). Six hundred new sharp curves do not. The results differ by 3.6 errors as frozen, 2.4 with the second fit, 1.2 to 1.6 with separate stars.
- SHO39's H2, clean discs are round-like (-0.09 +- 0.22): the second fit agrees, the first lies 2.1 errors lower. Not confirmed by this lane's own word.
- **For the adopted action** this is a standing difficulty of a few per cent in speed. Its own field for a flat disc turns 4 to 5 per cent slower than the round relation inside one disc length and 1 to 3 per cent slower beyond, and neither SPARC's clean discs as a whole nor these galaxies show that. Gate G10a is too coarse to notice (its line is 0.066 dex) and does not change.
- An idea from this page needs other galaxies: these are spent for this question.

## 6. Limits
- Everything hangs on the stars' mass profile at the level of a few per cent. The first fit pulls the colour slope to 1.41 (expected 1.0 +- 0.25) and the gradient to -0.056 dex per length (expected 0 +- 0.03): signs that the star model is strained.
- Discs tilted by up to 57 degrees ask for half the a0 of the steeper ones (0.44 against 0.83e-10 m/s^2). Tilts that are several degrees too large there would do it. Not explained.
- a0 itself is not measured here: within one fit the distance scale alone moves it from 0.71 to 0.99 or from 0.91 to 1.20e-10, and it trades against the star scale.
- Gas is measured in 270 of 616 galaxies and estimated in the others. The second fit did not check dust, tilts or gas masses. It used the first fit's solved fields, after repeating three of them on a finer grid and the star pulls of twenty galaxies with its own method (within about 4 per cent beyond one length, worse inside half a length).
- Both fits were written by agents of the same model.

## 7. What would decide it
Discs whose mass is mostly gas, mapped by radio telescopes: there the laws differ most and the stars matter least. SPARC's are used up, and BIG-SPARC (https://arxiv.org/abs/2411.13329) was not public when last checked.
SHO39's SPARC numbers use a fixed star gradient of 0.03 dex per length and ignore colours. In the galaxies tested here that rule gives A = -1.67, lower than the colours do, so it is not an obvious cause of SPARC's +0.88. Not tried on SPARC itself.

Checked against the outputs by another agent before publication (`REVIEW.md`, about the version before this one; its points are worked in).

Files: `p41_*.py` (sample, curves, fields, laws, fit, simulations, run, words), `SAMPLE.tsv`, `FETCH_LOG.md`, `parts/`, `s41_locked.out`, `s41_words.out`; after the run: `s41_after.py`, `s41_choices.py` and their outputs; `I1_independent/`; `DEPARTURES.md`. Not in git, rebuilt by the scripts: `raw/`, `cache/`, `I1_independent/i1_data.pkl`.
