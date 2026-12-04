# H2N2 departures (append-only)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-04): one timing case read before the code commit

- **What:** to size the run, `h2n2_numeric.py time canonical B4 192` was executed before the code commit (criteria
  87be9cbf08). It computed one graded-type case: canonical, B4, nd 192, l = 1, lower bracket, 50 digits.
- **Numbers seen:** lambda_w = 1.000000000000 (printed to 12 digits), lambda_2 = 2.2725795e-5, lambda_A = 8.671586645338
  (a scaled value; printed truncated), 2.7 s. Its checkpoint carries the tag `timing` and is not read by the grading.
- **Effect:** none on the criteria or the code's lines.
