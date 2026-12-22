# HFL4 RESULT: halo shapes of red galaxies under the peaked window law

> **Correction, 22 December 2026 (found while freezing [`HFL5`](../HFL5_cold_halo_shape/FROZEN_CRITERIA.md)).** This page lets the law's halo run on to all radii. Form B as adopted does not: by its rule 6 the law's halo ends at the third caustic, 30 to 72 kpc/h
> for these galaxies, and nearly all of Euclid's points lie outside it, where the rule puts ordinary cold dark energy. So what this page says about "the present field", "the round reading" or "form B" holds for **the law without its edge, not for form B as adopted**. Its numbers and words stand for that. HFL5 computes form B with its edge.

**SHORT on both footings, by more than any other law tried except the round reading: 0.024 on canonical and 0.026 on alt against Euclid's 0.146 +- 0.015 for all red galaxies, 8.3 and 8.2 errors too little, 7.1 and 6.9 at the top of its range. An independent program agrees (0.023 / 0.025).**
It is SHORT in every mass column, and for all red galaxies even if the faint outer light were as flat as the body of the galaxy (0.035 / 0.038).
**The same weight that brings the window law's pull at the Sun down also rounds its halos**, though for a different reason (below).

SHORT means that ordinary matter alone does not make the measured stretch under this law. It does not exclude the law: its own lane (`../PKW_peaked_windows/`) already states that with ordinary matter alone it fails the lenses, so more mass is needed there anyway. This page says what shape that mass must have.

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are fitted, m is chosen by hand. Footings canonical and alt, never pooled. Not blind: a hand calculation had already pointed to 0.03 to 0.06 and SHORT before the rules were frozen (f97133012c).

## Result

Each number is the law's shape signal over the **measured** round signal, as Euclid gives it; it is not the stretch of the law's own halo. In brackets the range the inputs allow, then measured minus law in errors of the measurement, at the middle / at the nearer edge, then the word.
The headline is m = 3. S-gauss is the plain soft window (m = 0).

| | measured | m = 3, canonical (the lane's word) | m = 3, alt (the lane's word) | m = 4, canonical / alt |
|---|---|---|---|---|
| red, log M* 10 to 10.5 | 0.202 +- 0.039 | 0.008 [0.004, 0.016], +4.9 / +4.7, SHORT | 0.009 [0.004, 0.017], +4.9 / +4.7, SHORT | 0.007 / 0.008, SHORT |
| red, 10.5 to 11 | 0.110 +- 0.022 | 0.017 [0.009, 0.031], +4.2 / +3.5, SHORT | 0.019 [0.010, 0.034], +4.1 / +3.4, SHORT | 0.016 / 0.017, SHORT |
| red, 11 to 11.5 | 0.163 +- 0.022 | 0.036 [0.022, 0.061], +5.7 / +4.6, SHORT | 0.038 [0.024, 0.065], +5.6 / +4.4, SHORT | 0.033 / 0.035, SHORT |
| **all red** | 0.146 +- 0.015 | **0.024 [0.014, 0.042], +8.3 / +7.1, SHORT** | **0.026 [0.015, 0.045], +8.2 / +6.9, SHORT** | 0.022 / 0.023, SHORT |

## Next to the other laws

All red galaxies, same galaxies, same measured outer light (`../HFL3_outer_light_shape/`), canonical / alt. The pull at the Sun is the extra part 1.1 kpc above the disc, in Msun/pc^2, from the quick look of the peaked-window lane (a rough disc, not yet repeated).

| law | halo stretch (measured 0.146 +- 0.015) | extra pull toward the disc at the Sun (about 14 wanted) |
|---|---|---|
| soft windows, m = 0 (S-gauss) | 0.114 / 0.125 | 58.3 / 65.9, far too much |
| m = 2 | not computed | 26.7 / 30.4, too much |
| peaked, m = 3 | 0.024 / 0.026 | 15.8 / 18.1, about right |
| peaked, m = 4 | 0.022 / 0.023 | 11.9 / 13.7, about right |
| present field of the theory | 0.047 / 0.051 | not on that disc; on the census discs its whole pull is 72 to 92 / 75 to 97, too much (`../BLW_window_law/BLW1_discs/`, unfinished) |

"About 14 wanted" is the measured 66.4 +- 2.2 less the roughly 53 of that disc's own stars, gas and bulge (a sum made in the review). So m = 0 and 2 pull too hard at the Sun, and m = 3 and 4 give too little stretch, with visible matter alone.

**Why the halos get rounder** (`hfl4_probe.out`, after the fact, two galaxies). The first explanation written here was wrong: that the weight reads the flat outer light as a layer and counts it for little. Take the weight's sight of the flatness away and the stretch does not come back; it falls further:

| shape over round signal, half-light radius 0.4 r_M, axis ratio 0.6, outer factor 0.5 | 4 r_M | 8 r_M | 16 r_M |
|---|---|---|---|
| m = 0 | 0.082 | 0.055 | 0.030 |
| m = 3, the law | 0.026 | 0.011 | 0.004 |
| m = 3, weight blind to flatness (a probe, not a law) | 0.015 | 0.004 | 0.001 |

So seeing the flatness adds stretch. What takes it away is where the weight looks: c = 1 - r^2/(3 s) is largest for windows centred on the galaxy and drops those centred beside it, and those carry most of the shape. The pull at the Sun comes down because a flat layer reads c = 1/3 and counts 1/27.
Two effects of one weight, so the exponent m moves both rows at once.
Far out, in the weak limit, the l = 2 part of the extra density is K q/r^2 of the round part (q the galaxy's own l = 2 moment, r the distance) with K = 5.33 for m = 0, 2.47 for m = 2, 2.06 for m = 3 and 1.77 for m = 4; the present field has between 3 and 4.5.

## What the missing mass has to do (after the fact, `hfl4_rest.out`)

With the stars as listed the law makes 0.60 to 0.65 of the round signal (alt 0.66 to 0.71). Whatever makes the rest has to carry 0.32 +- 0.04 (alt 0.36 +- 0.05) of the starlight's stretch, lying along the galaxy. With 1.7 times the stars it is 0.43 +- 0.08 (alt 0.38 +- 0.10).
Round hot gas alone would not do that, with these stars and these outer-light factors. Simulated ordinary cold halos have 0.195 for real red galaxies (raw value 0.285, see HFL3; [arXiv:1507.04301](https://arxiv.org/abs/1507.04301), sections 4.3.8 and 5). With such a remainder this law comes to 0.086 / 0.078 for all red, 4.0 and 4.5 errors short
(raw value: 0.115 / 0.102), and with 1.7 times the stars to 0.064 / 0.052, 5.5 and 6.3 short. How cold dark energy is shaped in this law's own field has not been computed.

## Independent repeat

**AGREES.** Another agent wrote its own program from the law as written, without seeing a shape number of this page or of the law's own lane (`blind/RESULT_PEAK.md`; its outputs, there called `out/`, are in `blind/outputs/`). It used the same outer-light factors.

| m = 3 | here | repeat |
|---|---|---|
| test galaxy (half-light radius 0.4 r_M, axis ratio 0.6), shape over round signal at 3, 6, 12, 25 r_M | 0.066, 0.031, 0.0125, 0.0040 | 0.066, 0.031, 0.0126, 0.0041 |
| red, three columns, canonical | 0.008, 0.017, 0.036 | 0.007, 0.016, 0.035 |
| red, three columns, alt | 0.009, 0.019, 0.038 | 0.008, 0.017, 0.037 |
| **all red, canonical / alt** | **0.024 / 0.026** | **0.023 / 0.025** |
| all red with the outer light as flat as the body | 0.035 / 0.038 | 0.035 / 0.037 |

It gives no frozen word, because it was asked for one range only; with any of its numbers and the ranges here the word is SHORT. On its own it names the same likely reason for the roundness as the review did: the weight goes to windows centred on the galaxy.

## Certified (HFL4.lean, exit 0, standard axioms only; the false twin fails 3 of 3)

Certified is small algebra; that these expressions belong to the law is put in by hand, and neither K nor any halo number is certified. Axioms are printed for three of the theorems (T2, T4, T5). For a lone Gaussian lump c = 1 - r^2/(3 s); a stretch r^2 g P2 has the Laplacian (r^2/s^2 - 7/s) times itself; a small stretch therefore changes c by 4/3 of the relative change of the density; in the round far pull the slope of the
weight drops out for any weight; a flat Gaussian layer reads 1/3 and a thread 2/3, which at m = 3 count 1/27 and 8/27.

## Checks

All pass (`hfl4_checks.out`): the strength function, solved here on its own, agrees with that lane's table; a compact round galaxy gives the galaxy law within 0.1 per cent and no stretch; m = 0 gives back HFL2's soft window; the far coefficients come out 2.04 and 1.77 (hand calculation 2.06 and 1.77);
halving every grid step moves the shape by 0.96 per cent (m = 3, line 1) and 0.06 per cent (m = 4). Both mutations FAIL as they must: the strength times 2/3, and the part of the potential that comes from the Laplacian left out.

**The first run was wrong in places and was replaced.** In 43 of 304 tables the shape signal blew up. For m = 3 with the measured outer light the word and the numbers are the same before and after. For m = 4 the first run's upper edges were nonsense (3.5 to 16) and its word for all red and for the two lighter columns was WITHIN THE BRACKETS; after the repair it is SHORT.
Cause, repair and test are in `DEPARTURES.md`; the first output is kept (`hfl4_predict_first_run.out`).

## Limits

- Ordinary matter only, the galaxy alone; neighbours are in the measurement and not in the prediction.
- The extra density is kept up to l = 4; the smoothed matter up to l = 16.
- One lensing measurement with uncalibrated shapes, read off figures. Lensing is taken equal to dynamics.
- No cut at small windows; a cut at 24 or 90 parsecs is far below the sizes that matter here. This is an argument, not a computation.
- The outer-light factors carry the doubts listed in HFL3. They do not matter for this word: with a factor of 1 it stays SHORT for all red (5.5 / 5.1 errors at the edge).

## Where things are

`hfl4_peak.py` (solver), `hfl4_checks.py`, `hfl4_tables.py`, `hfl4_predict.py/.out/.json` (words), `hfl4_rest` and `hfl4_probe` (after the fact), `HFL4.lean`, `HFL4_false_twin.lean`, `DEPARTURES.md`, `REVIEW_1.md` (another agent's check of this page; its points are worked in). `cache/` is not committed; `hfl4_tables.py` rebuilds it.
