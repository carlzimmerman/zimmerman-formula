# DR4OF1 departures from FROZEN_CRITERIA.md (append-only)

- **D-OF1-01 (scratch folder and unspecified seeds).** Section 10 named `real_research/data/widebinaries/dr4_extract_bulk/of1/`
  for the sky files; the lane's rules forbid writing anywhere under `real_research/data/widebinaries/`, so the sky files go to
  a temporary folder outside the repository (environment variable `OF1_SCRATCH`; never committed). Section 8 did not name the
  seeds of the direct alpha = 1.39 skies: they are 20261206300 + k (U) and 20261206400 + k (S). Section 7's twin skies use
  20261206500 + j (U) and 20261206510 + j (S). The direct pool (alpha = 1.39) is built with seed nz.SEED0 - 2, the uniform-e
  pool with nz.SEED0 - 1 (DR4SX1's flat-pool seed; identity checked as P0). Made before any number was fitted.

- **D-OF1-02 (implementation readings, written after the fits ran; no word changed by them).** (i) The weighted medians use a
  3,000-bin log histogram per cell with linear interpolation (resolution about 0.3 % of vtilde, below the cell errors).
  (ii) Errors come from a numerical Hessian, not a profile scan; a parameter at its bound (eta = 3.0, the upper bound of
  term (f); the e-with-a fit) prints a zero or meaningless error, and those rows are read as "at the bound". (iii) The
  per-footing gamma information row is uninformative: the frozen gamma fit carries its own normalisation (kappa), which absorbs
  a flat vtilde factor exactly, so dividing the data by the flat factor returns the same gamma-hat. (iv) Forward selection
  stopped when no added term lowered AIC by more than 2; the IDENTIFIED test was run on every single term other than (a) and on
  the forward-selected model, as section 5 reads. (v) The twin T_N failed (flat a -0.0086 +- 0.0037, 2.3 sigma): the
  importance-weighted uniform-e reference and the directly drawn alpha = 1.39 skies differ by about -0.009 in a flat scale;
  this is quoted as a stated systematic of about 0.009 on rho in RESULT.md.
