# NDT1 AMENDMENTS (FROZEN_CRITERIA.md is never edited)

## A1 (POST HOC: written after ndt1_derive.out, before any tail number). KA6 named the wrong limit.
- Frozen KA6: "the dispersion at s = 0 is the ordinary dust Jeans relation omega^2 = -K N0 + N0 k^2/m".
- At s = 0 the polarization is not frozen: W''(0) = K, so P still responds. Evaluated exactly as written, the residual is
  -K N0 k^4/(mu^2 (k^2 + mu^2)), not 0. **KA6 as frozen FAILS.** The error is in the criteria's statement, not in the
  dispersion: the dust-Jeans relation is the limit kappa -> infinity (P frozen), and that limit passes with residual 0
  (ndt1_derive.out, "KA6_s0_jeans", mislabelled in the script; its note says kappa -> infinity).
- Consequence, as the rules require: the N3b stability words rest on KA6, so **N3b is NO VERDICT as frozen** on both
  footings. The POST HOC reading (with the corrected known answer) is reported beside it and is never the graded word.
- Note: the T0 reading (N0 = N_tot = 0) does not depend on the formula: every term of omega^2 carries the factor N0, so
  omega^2 = 0 identically there. That is stated as a POST HOC reading too.
- No other criterion changes.
