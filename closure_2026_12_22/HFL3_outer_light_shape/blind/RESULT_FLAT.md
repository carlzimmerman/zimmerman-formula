# HFL3, blind repeat of FLAT-A and ROUND

**Verdict: with the measured rounder outer light, the present field equation (FLAT-A) is SHORT for all red galaxies on both footings: 0.045 canonical and 0.050 alt against a measured 0.146 +- 0.015. Even the top of its range misses by 4.4 and 3.9 errors. ROUND is SHORT everywhere.**
Information only; footings never pooled; kappa = 1/2, 5.41 and L* are fitted.

Not fully blind: the FLAT-A all-red pair of the first run was shown to me in the session header (a commit title) before I started. Nothing was tuned to it. The column values and ROUND were not seen.

| red column | measured | law, footing | predicted [lo, hi] | gap, middle | gap, near edge | word |
|---|---|---|---|---|---|---|
| 10-10.5 | 0.202 +- 0.039 | FLAT-A canonical | 0.016 [0.009, 0.034] | 4.7 | 4.2 | SHORT |
| | | FLAT-A alt | 0.018 [0.009, 0.037] | 4.7 | 4.2 | SHORT |
| | | ROUND (both) | 0.002 [0.001, 0.004] | 5.1 | 5.0 | SHORT |
| 10.5-11 | 0.110 +- 0.022 | FLAT-A canonical | 0.033 [0.020, 0.062] | 3.5 | 2.2 | SHORT, FRAGILE |
| | | FLAT-A alt | 0.036 [0.022, 0.067] | 3.3 | 1.9 | WITHIN THE BRACKETS |
| | | ROUND (both) | 0.005 [0.003, 0.010] | 4.7 | 4.5 | SHORT |
| 11-11.5 | 0.163 +- 0.022 | FLAT-A canonical | 0.067 [0.044, 0.115] | 4.3 | 2.2 | SHORT, FRAGILE |
| | | FLAT-A alt | 0.073 [0.048, 0.125] | 4.1 | 1.7 | WITHIN THE BRACKETS |
| | | ROUND (both) | 0.014 [0.009, 0.029] | 6.7 | 6.0 | SHORT |
| all red | 0.146 +- 0.015 | FLAT-A canonical | 0.045 [0.029, 0.081] | 6.9 | 4.4 | SHORT |
| | | FLAT-A alt | 0.050 [0.032, 0.088] | 6.6 | 3.9 | SHORT |
| | | ROUND (both) | 0.008 [0.005, 0.017] | 9.4 | 8.8 | SHORT |

ROUND has no a0 in it, so it is one number for both footings. HFL1's outside-pull bracket (0.03 a0, downward, 0 to 2 per cent) is left out, as in HFL3's Method.

Checks: the old blind program reruns to the same printed numbers. Factor 1 returns its baseline to six digits. The ramped light's moment agrees with a separate adaptive integration within 0.1 per cent. A direct solve at F = 0.48 equals the straight-line join within 1e-6. Mutation (F on the round part too) FAILS as it must: star mass 0.84, round signal off by 9 per cent.
The ramp for the Wang light is counted in that profile's own half-mass radii.

What the words hang on (after the fact, v_checks.out, v_tail.out):
- All red: robust. SHORT without the unreadable low-mass z3 bin and without the light or mass bracket. All F values would have to be 1.36 (canonical) or 1.22 (alt) times larger to drop below 3 errors, 1.61 or 1.45 to drop below 2. With F = 1 all red is not SHORT, so the word does rest on F (the low-mass column is SHORT either way).
- The two heavier columns: not robust. F larger by 10 or 4 per cent removes the canonical words; F smaller by 3 or 6 per cent would give the alt columns SHORT, FRAGILE. The footings do not really differ here.
- Brackets add in quadrature. All pushed up together they give 0.158 / 0.171 for all red, which reaches the data.
- Units: F is defined with 1 - b/a, the estimator uses (1 - q)/(1 + q). Converting lowers F by 5 to 10 per cent and the prediction by 5 (all red); gaps grow to 4.7 / 4.2.
- One factor for all l >= 2 is fine here: only l = 2 enters. But a 3D factor in 3D radius reaches the sky earlier (for F = 0.42 the sky factor is 0.66 at 3 and 0.46 at 5 half-light radii).
- Most of the signal comes from far out: 69 per cent of the all-red f (at F = 1, canonical) is made by flattened light beyond 6 half-light radii, 45 beyond 10, 14 beyond 20 (low-mass column 81, 63, 30).
  There the n = 4 light and the constant F are extrapolated; the mass per light is assumed constant.
- F is an average over stacks. If F varies with mass inside a column, with redshift, or with companions, no bracket covers it.
- Neighbours are left out of the prediction but not of the measurement. SHORT means the galaxy's own light does not do it alone, not that the law is excluded.
