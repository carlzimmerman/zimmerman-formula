# RCR1: can RC100 be refit without the NFW halo?

RC100 (100 discs at z = 0.6-2.5) quotes baryon masses that come out of a fit with NFW dark-matter halos. This lane
throws those away. It rebuilds each galaxy's baryons from the paper's own halo-free inputs (stellar mass from colours,
plus gas from a standard scaling) and predicts the rotation speed at the half-light radius three ways: the law with a
constant a0, the law with a0 rising as H(z), and LCDM with a halo assigned in advance (no fitting).

**Answer:** the law with a constant a0 matches within the stated uncertainties on both footings. It is the closest of
the three models, but the uncertainties on the baryon masses are too large to rank the three. Every model predicts
somewhat too much speed, and more so at high redshift. The halo fit had already lowered the baryons below this same
prior by about 0.12 dex. RC100's raw rotation curves are not public, so this is as far as the table goes.

Files: `RCR1_CRITERIA.md` (frozen rules), `FETCH_LOG.md` (what is public), `rcr1.py` (code), `score.out` (the read),
`rcr1_MUTATE.out` (the planted-rise twin, not caught), `RESULT.md` (full result), `RCR1.lean` / `RCR1_MUTATE.lean`.
Adopts nothing.
