# WBJ2 result: why the far sample's halves disagree: chance is strained but nothing better is found

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** two sentences made exact in [ADDENDUM_A.md](ADDENDUM_A.md); no word changes.

2026-12-23. **Information only: adopts nothing, moves no gate word, changes no registered label.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone before any program. Not blind to the gap itself.

[WBJ1](../WBJ1_two_samples_ordinary_causes/RESULT.md) found that the near half of the far sample (250 to 375 pc) reads like the law and the far half (375 to 500 pc) like Newton.

## Four tests

| test | canonical | alt |
|---|---|---|
| **T1, chance:** the biggest gap among 14 ways of cutting the sample in two, against 512 Newton skies | **CHANCE IS STRAINED, FRAGILE,** p 0.022 | **the same,** p 0.014 |
| **T2, errors too small?** scatter of random halves, real over skies | **ERRORS FINE,** 1.14 | **ERRORS FINE,** 1.17 |
| **T3, unequal shares of hidden stars** on Newton's sky | **STRAINED,** p 0.022, needs 99 and 96 of 100 pairs | **STRAINED,** p 0.018, needs 100 and 98 |
| the same on the boosted sky | CANNOT, p 0.001 | CANNOT, p 0.0004 |
| **T4, the same stars with DR3's motions:** gap seen / expected | **CANNOT TELL,** 0.105 / 0.120 +- 0.048 | **SAME IN DR3,** 0.140 / 0.134 +- 0.043 |

- **A gap this large turns up in one Newton sky in 45 (alt 70).** With no hidden stars in the skies it is 1 in 130 on both, NOT CHANCE; on boosted skies 1 in 10 and 1 in 8, CHANCE IS ENOUGH.
- **Hidden stars are no way out.** The fit passes its line only by giving nearly every pair a hidden star and changing the masses by 10 per cent. [WBJ4](../WBJ4_hidden_share_from_motion_changes/RESULT.md) sees the motions change in 2 pairs of 100.
- **It is no passing fault of DR4's motions:** DR3 shows the gap at about the size expected from its larger errors. A fault common to both would stay hidden, since DR4 contains DR3's data.

## Where the gap sits

- **Not in brightness, colour, mass, sky height, RUWE, motion error or sideways speed.** Distance stands out (3.0 / 3.2 errors); next come the direction of the pair on the sky (2.6 / 2.8) and the brighter star's magnitude (2.1 / 2.4), which goes with distance.
- **Not smooth in distance.** Above Newton's sky, in seven slices from 0 to 500 pc over both samples: +0.06, **+0.21**, -0.04, **+0.20**, +0.11, -0.04, +0.02 (canonical; errors 0.05 to 0.10). A real effect of gravity does not switch on and off twice with distance. Only 1 Newton sky in 500 (alt 1 in 57) is as rough.
- **In the middle speeds of a few hundred pairs.** Fitting the whole spread of speeds (WBJ3's way, afterwards, no vote) neither half wants a boost: near A = +0.10 +- 0.18, far -0.47 +- 0.21, where 1 is the law. The near half has 373 and 613 pairs in two weak-pull bins whose middle speed is 11 and 5 per cent high, with no surplus of fast ones.

## What it means

**The far sample is rougher than our made-up skies,** in cuts, in slices and in the shape of its speeds (WBJ3: no fit). Its errors come out 14 to 17 per cent too small, not enough to explain that. What makes it rough is not found.

If the disagreement is counted as an error, the joint number of WBJ1 in three parts (U, near, far) moves from 2.4 to 1.5 errors above Newton and from 1.9 to 1.3 below the law (canonical; alt 2.7 to 1.7 and 1.9 to 1.3): **neither is excluded.** That is the fairest reading of these pairs today.

## Checks

C1 (halves as in WBJ1), C2 (fresh skies agree with WBJ1's within 0.006) and C3 (a planted gap of the size 1.36 is found every time; one of 1.18 half the time) pass. DR3's frame correction cuts the mismatch of bright stars from 0.049 to 0.021 mas a year.

Guess beforehand: T1 STRAINED (right), T2 fine (right), T3 CANNOT (it passed its line by an absurd share), T4 SAME (alt only).

## Files

`wbj2.py`, `wbj2_grade.py`, `wbj2_after.py`, their `.out` and `.json` files, `DEPARTURES.md`. Frame correction: [Cantat-Gaudin and Brandt 2021](https://arxiv.org/abs/2103.07432).
