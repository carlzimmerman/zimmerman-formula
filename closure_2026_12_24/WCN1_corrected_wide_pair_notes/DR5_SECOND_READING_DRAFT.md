# DRAFT for Carl: a second reading of the Gaia DR5 registration (DR5PRE1), fixed before the data

2026-12-24. **A draft. Not registered, not in force, not deposited.** It becomes a rule only if Carl adopts it in a new dated file. DR5PRE1 (10.5281/zenodo.24764094) is not edited. kappa = 1/2 is FITTED; canonical and alt are never pooled.

## Why

DR5PRE1 predicts gamma = 1.0725 (canonical) and 1.0900 (alt) for the third of the pairs with the best images, read by the frozen DR4 pipeline. Three things found since then are in that pipeline and in the DR4 numbers behind the prediction:

1. it uses parallaxes as published, without Gaia's own correction;
2. it subtracts the two stars' motions as if both stars were seen in the same direction, which adds speed in wide pairs;
3. its last cut depends on one random seed.

Better data do not remove the second, and DR5 will have a parallax correction of its own that the frozen pipeline would not use. Both can lift the value, so SUPPORTED could come partly from the pipeline itself.

How much this matters shows on DR4's own clean third, the 2,472 pairs that motivated the prediction (`reruns/wcn1_clean_many.out`; average of 200 random steps of the fit, because one step alone scatters by 0.01; the error of each value is 0.065 / 0.058):

| clean third of DR4 | canonical | alt |
|---|---|---|
| as registered | 1.078 | 1.069 |
| Gaia's parallax correction | 1.064 | 1.051 |
| motions as vectors | 1.079 | 1.040 |
| both | 1.050 | 1.028 |
| the prediction | 1.0725 | 1.0900 |

The single fit quoted in DR5PRE1 is 1.065 / 1.0775. With both repairs the values fall by 0.028 / 0.041. That is well inside DR4's error, but not inside the error DR5 needs (0.024).

## The rule

1. **DR5PRE1 is scored as written,** with its own words.
2. **Beside it, on the same pairs, a repaired reading:** Gaia's parallax correction as DR5 publishes it, star by star; motions with north and east taken at each star and the pair's shared motion through space taken out (`wbm2_data.pairs`, `vector=True`); the last cut with 200 seeds, 1 to 200, and the
   average of the fits. Same errors, same thresholds.
3. **SUPPORTED is claimed only if both readings give it.** EXCLUDED is claimed if one gives it and the other does not give SUPPORTED. In every other case the word is UNDECIDED. Both readings are always printed side by side.
4. Both programs are frozen by their sha256 before any DR5 file is opened.

## Open for Carl

- whether to adopt it, and whether the prediction itself should stay at 1.0725 / 1.0900.
