# WBM8: second program for WBM2 and WBM3

**FAVOURS NEWTON, FRAGILE.** With orbit shapes and sizes measured on the pairs themselves, both samples together sit on Newton's sky and about 4 errors from the law's, on both footings. The word hangs on the orbit shapes: with the published
shapes it drops to LEANS NEWTON, with somewhat steeper sizes on top to CANNOT TELL. Same pairs as before: not new evidence. Newton is what form B predicts for wide pairs, so this is no win for it. The registered label stays UNDECIDED.

| systematic errors in; share: 0 = Newton, 1 = the law | canonical | alt |
|---|---|---|
| gamma of the repaired pairs, near (7,408) / far (13,084) | 1.0665 / 1.0460 | 1.0884 / 1.0258 |
| Newton's skies, near / far | 1.0535 / 1.0443 | 1.0565 / 1.0429 |
| the law's skies, near / far | 1.2104 / 1.2038 | 1.2484 / 1.2274 |
| from Newton / from the law, together | +0.12 / -3.89 | +0.09 / -3.96 |
| **share, together** | **0.03 +- 0.24** | **0.02 +- 0.23** |
| share near alone / far alone | 0.08 +- 0.42 / 0.01 +- 0.24 | 0.17 +- 0.29 / -0.09 +- 0.25 |

| row (one change) | word | share canonical | share alt |
|---|---|---|---|
| published shapes | LEANS NEWTON | 0.45 +- 0.26 | 0.38 +- 0.22 |
| published shapes, steeper sizes | CANNOT TELL | 0.49 +- 0.28 | 0.40 +- 0.24 |
| published shapes, sizes a^-1.6 | FAVOURS NEWTON | 0.15 +- 0.26 | 0.10 +- 0.25 |
| sizes a^-1.6 / steeper sizes | FAVOURS NEWTON, both | -0.27 / 0.05 | -0.20 / 0.03 |
| no hidden stars / 0.373 / slow only | FAVOURS NEWTON, all | 0.14 / -0.19 / 0.02 | 0.13 / -0.20 / 0.01 |
| 0.179 before the cuts / shapes from the other sample / law's sky 0.028 lower | FAVOURS NEWTON, all | 0.06 / 0.00 / 0.03 | 0.04 / 0.01 / 0.02 |
| systematic errors doubled; near alone | LEANS NEWTON | 0.03; 0.08 | 0.02; 0.17 |
| shown, no vote: published shapes and no hidden stars | CANNOT TELL | 0.54 +- 0.25 | 0.45 +- 0.23 |

**Shapes** (e^alpha at 0.6, 2.5, 8, 20 kAU): 1.50 +- 0.07, 1.60 +- 0.08, 1.01 +- 0.11, 0.84 +- 0.19; misfit 12.2 for 12. Wide orbits are rounder than close ones. The published shapes fit our directions badly: 27 for 6 means under 2 kAU, 28 for 10 means above.
**Sizes** a^-x, x changing at 5 and 15 kAU: 1.48 +- 0.05, 1.83 +- 0.05, 1.99 +- 0.07. One near bin left out, where the two counts of chance pairs differ by 2.2 errors.

**Checks.** Planted Newton and planted law come back (shares -0.03, -0.02; 1.05, 0.96). Failed lines: one planted corner of four 0.03 off (2.5 errors of the mean, 0.4 of one list); far thermal Newton skies 0.02 above the value in WBJ1's rules, unexplained.
Lowering both far skies by 0.02 leaves the main word, and turns the row with published shapes to CANNOT TELL. A fault in my own sampler was found and repaired before any gamma of the repaired pairs was read (`DEPARTURES.md`, 8).

**What could still fool it.** The shapes: they carry the word, and the same directions with other hidden stars or noise would give other shapes. A law that changes shapes is not modelled. 18 cases of skies were run; all are in `wbm8_gamma.out`.
Not fully blind: one-line summaries of WBJ1 to WBJ6 were seen beforehand, nothing of WBM2 or WBM3.

## The outside test on the first program (`wbm8_first_program.py`, by the checker, no vote)

The rebuild asked for it: thermal orbits have no preferred direction, so mean cos 2 psi must be 0. **The first program (WBM2, WBM3) passes:** at most 0.002 off at 3, 8 and 20 thousand au, with either law of sizes. Its middle speeds agree with a third program, written for this, to 0.3 per cent for alpha 0.5 to 2.
Its own far Newton skies with thermal orbits and no hidden stars read 0.986 / 0.984 +- 0.004, not the 0.979 quoted in WBJ1's rules (made before the repairs). Against the rebuild's 0.997 / 0.995 +- 0.007 that is 0.011, 1.4 errors: most of the unexplained difference is gone. Near: 1.002 / 1.006 +- 0.008.
