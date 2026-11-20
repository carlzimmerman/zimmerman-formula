# CAG6 AMENDMENTS

## A1 (code fix, after the first partial run; changes no criterion)
The first run stopped with a singular-matrix error in the within-P / within-R constant fits: `models()` also fits H1b on a
subset where every row has the same class, so the design matrix is rank deficient. Fixed by `numpy.linalg.pinv` in place of
`inv` for the covariance (identical results on full-rank fits). Seen before the fix: the checks (all PASS), the primary table
and the 8 model fits on both f_hot brackets for the canonical footing (no model acceptable). No row, error, observable or
decision line changed.
