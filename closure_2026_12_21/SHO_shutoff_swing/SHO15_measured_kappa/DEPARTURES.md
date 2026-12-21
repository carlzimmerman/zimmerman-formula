# SHO15 departures from PLAN.md

1. **Error floor in route B.** The planned control failed for route B: mocks came back low by 0.028 in ln a0, 0.36 and 0.37 of the
   statistical error, limit 0.33 (`sho15_mocks_firstrun.out`; route A passed). Under the plan that means NOT EVALUABLE. Cause: the
   fractional floor was taken as a fraction of the observed speed, so points scattered low got more weight. Fix: fraction of the fitted
   speed, two re-weighting passes. The mocks then pass (0.16 of the statistical error); the 0.012 that remains is not corrected for.
   The fix was chosen on the mocks, but the first real-data values had already been seen. It moves route B from kappa 0.550 to 0.548.
   Every number of the first run is kept in `sho15_fit_firstrun.json`; `sho15_mocks.py --planned` reproduces the failure.
2. **Added after the result, not used for the final number.** Two harder readings of the budget (`sho15.out`, sections 3 and 6b): disc
   geometry with one sign in both routes, and a common mass-to-light error that route B may not pull back.
3. **Correction to the wording of section 7.** "One sign for both routes" does not hold: disc geometry, error model, quality cut and law shape have opposite signs in A
   and B. Section 8 was applied as written, with the signs as they came out; the partial cancellation this gives is stated in RESULT.md.
