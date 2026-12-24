# WBM6 result: the fast pairs look like HIDDEN STARS; the clean rest LEANS NEWTON, FRAGILE; the test of clean against dirty pairs was too weak to decide

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2 is FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone first; changes: `DEPARTURES.md`.
**Not new evidence:** the same 20,472 pairs as every reading before. Form B predicts Newton for wide pairs, so Newton is no win for it.

## A. Who are they? HIDDEN STARS, near and far

Faster than 1.2 times circular: 272 near, 668 far. Orbits and noise make 30 and 59. Each fast pair was set against 4 slow twins; 42 sign tests, p values corrected for all of them.

| | near, fast / twins | far, fast / twins |
|---|---|---|
| Gaia's one-star fit disturbed (RUWE > 1.1) | 0.272 / 0.037 | 0.248 / 0.035 |
| motion changed from DR3 to DR4 | 0.092 / 0.013 | 0.051 / 0.016 |
| a star too bright against its partner | 0.188 / 0.119, does not show | 0.207 / 0.131 |
| BOTH stars disturbed | 0.007 / 0.001 | 0.002 / 0.001 |
| share of the excess: bad errors | 0.03 | 0.04 |
| strangers and loose groups / pairs coming apart | 0.02 / -0.05 +- 0.07 | 0.00 / 0.02 +- 0.04 |
| masses wrong by a further 20 per cent | 0.14 | 0.10 |
| the law's boost, canonical / alt | 0.19 / 0.24 | 0.12 / 0.15 |

- **Only one star of a pair is disturbed,** its partner no more often than in twins. Bad sky patches, scan directions, the error ellipse, crowding and age show nothing.
- **How many hide a star is not measured.** Afterwards, without any model: at least 0.33 +- 0.03 (near) and 0.31 +- 0.02 (far) of the excess shows a sign beyond its twins. **About two in three fast pairs show no sign;** for them the word rests on the other suspects being too small.
- **Our made-up hidden stars are not the real kind.** The frozen count gives 1.12 +- 0.11 and 1.24 +- 0.08 of the excess, more than all of it. RUWE alone asks for 1.8, changed motions alone for 0.2 to 0.3. Afterwards: the disturbed star's image is also misshapen in 0.66 / 0.52 of these pairs, its partner's
  in 0.03 / 0.01, and it is 0.18 +- 0.05 / 0.20 +- 0.05 mag too bright. That is what a slow companion half resolved by Gaia would do; our model holds no such image effect.
- Two signs first listed under "errors", scan-angle and image-shape signals, show strongly. The same companions would make them, but they do not exclude trouble in the image of one star.

## B. The clean rest

A cut that does not use the pair's speed keeps 4,475 near and 7,818 far pairs. Share of the law's boost (0 Newton, 1 the law):

| cleaning removes | canonical: share, errors from Newton / law | alt |
|---|---|---|
| no hidden stars | 0.26 +- 0.28, +0.9 / -2.5 | 0.19 +- 0.23, +0.8 / -3.1 |
| all hidden stars | 0.35 +- 0.26, +1.4 / -2.2 | 0.27 +- 0.22, +1.2 / -3.1 |

- **Word: LEANS NEWTON.** Alone, canonical LEANS NEWTON and alt FAVOURS NEWTON. Near 0.12 to 0.25, far 0.21 to 0.43.
- **FRAGILE** by 4 of 11 rows: near alone, far alone and doubled systematic errors give CANNOT TELL; **the published orbit shapes turn it round, to LEANS TO THE BOOST** (0.56 to 0.79). As in WBM3, all hangs on how round the widest orbits are.

**Clean against dirty, the point of the lane: NO DIFFERENCE SEEN, and it could not have been.** Dirty minus clean is -0.03 +- 0.29 (canonical) and +0.16 +- 0.26 (alt); near alone +0.20 +- 0.44 and +0.32 +- 0.38. Hidden stars should give only 0.1 to 0.2; only 0.373 of the mix (0.6 to 0.7) would have
shown. The far dirty pairs also miss the speed scale a vote needs (1.08). So this neither finds a boost in both halves nor hidden stars in one.

**The count of fast pairs does differ** (shown, no vote). They are 2.4 +- 0.3 (near) and 2.5 +- 0.2 (far) times as common among dirty pairs as among clean ones; a boost would give 0.9. But **106 and 249 clean pairs are still fast,** against 19 and 35 from Newton and 49 / 57 and 81 / 92 from the law. No sign
here explains them. The cut leaves many hidden stars in, or something is missing.

## Checks

K1, K3, K4 pass. **K2 failed first,** before any real speed was read: the count took slow twins as free of hidden stars. Mended, it passes, but reads up to 0.12 low and scatters by 0.12 to 0.21, more than the errors quoted above. The checker's own program (`wbm6_second.py`, own matching) gives RUWE 0.272 / 0.029 near and 0.249 / 0.041 far,
a misshapen image in 0.71 / 0.60 of the disturbed stars against 0.01 / 0.02 of their partners, and the disturbed star 0.18 +- 0.17 / 0.18 +- 0.05 mag too bright (near not significant there).
Part B has the frozen 64 skies in every case.

## What could still fool it

The orbit shapes. The changed-motion sign holds DR4's own noise, so the cut is not perfectly blind to speed. The catalogue has already removed pairs whose radial speeds differ, so that test could see nothing. Gaia's lists of doubles cover only the near pairs. The errors' share assumes noise at most 1.54 times the quoted one,
with tails as fat as all changes of motion allow. Sharp images of fast pairs and slow twins (PAO2) would test the word directly.

Guess beforehand: hidden stars near, less sure far; clean LEANS NEWTON, FRAGILE by the shapes; DIRTY FASTER. The last was wrong.

Files: `wbm6_signs.py` (signs, cut), `wbm6_sky.py` (made-up skies), `wbm6_chance.py` (strangers), `wbm6_fast.py` (part A), `wbm6_after.py` (afterwards, no vote), `wbm6_clean.py` (part B), each with its output.
