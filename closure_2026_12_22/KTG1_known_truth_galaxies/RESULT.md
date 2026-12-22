# KTG1 RESULT: our outer step is no longer 7 to 11 errors strong; a calm simulated galaxy fakes one of the same size, but never one so even in direction

2026-12-22. Criteria 07dca7f2b7 (alone, first), programs and checks 7a71a7cb54 (before any result). Information only; adopts nothing; no gate word moves.
kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt never pooled. Data: star catalogues of arXiv:2612.13932 (ClearPotential Collaboration, CC BY 4.0), drawn from the simulated galaxies h277 (N-Body Shop) and m12i (FIRE-2), 10 random chunks each.
**This tests the methods, not the law. It is no evidence for or against form B, and none for a halo.**

## Frozen words

| | canonical | alt |
|---|---|---|
| **Test 1, the step beyond 12 kpc** (Cepheids +11.1 +- 1.5 / +10.2 +- 1.5 km/s) | **STRUCTURE CAN MAKE THE STEP**: 1.3 errors in h277, 0.3 in m12i | **STRUCTURE CAN MAKE THE STEP**: 1.2 and 0.3 |
| **Test 2, pull toward the disc** (66.4 +- 2.2): SYN18's action | DEPENDS ON THE GALAXY: 6.5 errors before, now 4.0 (h277) / 2.1 (m12i) | DEPENDS: 9.1, now 5.5 / 2.9 |
| BLW's plain windows | DEPENDS: 8.5, now 5.1 / 2.7 | STILL FAILS: 11.4, now 6.9 / 3.7 |
| form B's exact-field reading | did not fail before (2.0) | NO LONGER FAILS: 3.9, now 2.4 / 1.3 |

## 1. The step
- In h277 the usual balance, applied in twelve directions 30 degrees apart, reads steps of -2 -5 -12 -10 +1 +11 +17 +10 -3 0 +1 -1 km/s where the galaxy's own average has none: rms **8.1 km/s**. Scaled to the Milky Way's in-and-out motion it is 7.5. In m12i the rms is 33 (scaled: 8.1).
- h277 is a fair stand-in: its young stars drift in and out by 9.8 km/s beyond 12 kpc, the Milky Way's Cepheids by 9.0. m12i is not (36).
- **"Two kinds of star agree" is not a safeguard.** In h277 young and old stars show the same false step (correlation +0.91).
- One direction's speed beyond 12 kpc is off by about 7 km/s, 3.6 per cent, in h277 and by 8 per cent in m12i. MGR1's "7 to 11 sigma" for the step holds only its listed errors and should not be quoted without this.

## 2. What still speaks for a real step (after the fact, no frozen word)
- **It is too even.** The Milky Way's Cepheids stand +13 +14 +15 +16 +16 +11 km/s above form B canonical in six slices over 120 degrees (chi2 3.7 for 5). h277's false steps swing with direction. Of 36 directions 5 have the size over both 60 and 120 degrees; **none of them is as even** (chance at most 2 in 10 million each).
  The same for m12i's young stars (0 of 13; four of those could not be scored) and for old stars in both (0 of 18; the nearest has 1 chance in 50).
- So the size of the step no longer tells against a smooth model, its evenness still does. Two galaxies, one of them calm, cannot say how rare an even false step is.
- What remains possible is an error that is the same all round. The method has one: over the whole ring young and old stars differ in the step by 5.8 km/s in h277 and 4.3 in m12i, though both feel one pull.

## 3. The streaming correction does not protect
NCM1 subtracted the terms for a steadily turning pattern and found that they remove only 3 to 7 km/s. The same terms take steady test patterns out cleanly (1.7 down to 0.1 km/s), **but in h277 they make the false step worse at every pattern speed** (8.1 becomes 8.8 to 15.9).
h277's disc is not a steady pattern. NCM1's T1 word therefore holds for steady patterns only; its kick test (T4) and GAX1's closing of it on canonical are not touched here.

## 4. The pull toward the disc
- From place to place the usual reading scatters by 4.4 per cent in h277 and 9.7 in m12i. The bar on 66.4 becomes 3.7 or 6.8 instead of 2.2. Averaged round the whole ring, m12i reads 70.9 against a true 71.1: the method is right on average.
- Laws that miss by 14 or more still miss in the calm galaxy. The row stays a real obstacle for SYN18 and for BLW's plain windows; it does not separate anything closer than about 11 Msun/pc^2 (3 errors, h277).
- The published 66.4 +- 2.2 itself was not re-read (nor was it by RKZ2), so it is not known whether its bar already holds some of this.

## 5. Checks
- All pass (`ktg1_checks.out`): my own discs give back 230 km/s and 70 Msun/pc^2; the settled control galaxy shows steps of 0.6 km/s, all of it noise, and a pull even to 3.6 per cent, all noise; a planted +11 km/s comes back as +10.5; a planted 10 per cent in vertical speed as +20.9 per cent.
- The checks caught three faults of mine before any result was seen: a biased solar velocity, a control made of stars that are not settled, and a fit reading 18 per cent low with few stars (DEPARTURES D2, D3, D5).
- h277's false step is there in bare mean speeds (rms 6.6), with SB1's fixed density length (6.7) and in both halves of the data. **For the old stars most of it is the method:** 7.5 as frozen, 3.2 with SB1's fixed length, 2.7 in bare speeds. So the giants' step (+10.8 +- 2.7) is weakened less than the Cepheids': about 2.6 errors with a fixed length (by hand).

## 6. Limits
- Two galaxies. Twelve overlapping directions are about six independent ones, and h277's false step is one feature seen from several sides.
- **h277's true pull was not used** (a 2.3 GB snapshot, not fetched): its steps are against its own average, so an all-round error is unseen and 8.1 is, if anything, too small. In m12i, where the truth is known, that part is +3.3 (young) and -1.0 (old).
- m12i's pull table is coarse: dropping every second node moves the true step by 1.9 km/s and the pull by 3.8 per cent, an overestimate of its error.
- No measuring errors, dust or crowding in the views used. The network that draws the stars may smooth fine arms.
- Not reviewed by a second reader. No Lean certificate.
- The authors call the files preliminary and ask to be spoken to before use in a paper or talk. Nothing here goes into a deposit or a post before that is done.

## Files
`ktg1_fetch.py` (reads columns over the web; stars kept outside git in `_external_data/ktg1_mocks`), `ktg1_core.py`, `ktg1_checks.py`, `ktg1.py DATA 1|2`, `ktg1_after.py`, `ktg1_redteam.py`, with `.out` and `.json`; `DEPARTURES.md`.
