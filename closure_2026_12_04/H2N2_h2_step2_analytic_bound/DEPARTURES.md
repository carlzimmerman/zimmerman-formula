# H2N2 departures (append-only)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-04): one timing case read before the code commit

- **What:** to size the run, `h2n2_numeric.py time canonical B4 192` was executed before the code commit (criteria
  87be9cbf08). It computed one graded-type case: canonical, B4, nd 192, l = 1, lower bracket, 50 digits.
- **Numbers seen:** lambda_w = 1.000000000000 (printed to 12 digits), lambda_2 = 2.2725795e-5, lambda_A = 8.671586645338
  (a scaled value; printed truncated), 2.7 s. Its checkpoint carries the tag `timing` and is not read by the grading.
- **Effect:** none on the criteria or the code's lines.

## D2 (2026-12-04): TW-N's reference value is a minimum over nd 16 / 20 / 24, not nd 16 alone

- **What:** the criteria (section 5) ran TW-N at nd 16 only, against FBR1 / H2N1's min omega^2 -0.14744782 /
  -0.059234171. That reference is the minimum over H2N1's (and FBR1's) three rungs nd 16, 20, 24; at nd 16 alone the
  minimum is -0.13478130 / -0.05701640. The lane's nd 16 values equal H2N1's stored nd 16 values exactly (rel 0.0),
  so the code reproduces the record; the frozen line compared against the wrong rung set. TW-N is extended to nd 16,
  20, 24 (H2N1's own TW1 set) by `h2n2_twn_ext.py`, and the line is read as the minimum over those rungs, as the record
  defines it. Pass line (1e-6 relative) unchanged.
- **Numbers seen before the change:** the twins output (TW-S lane: lambda_2 < 0 on every rung, -3.0748 to -3.1192;
  TW-S H2N1 reproduction rel 0.0; TW-N nd 16: -0.13478130 / -0.05701640, lambda_A < 0 in 5 of 10 cases), and H2N1's
  stored per-rung noscreen minima (nd 20: -0.14744782 / -0.05470783; nd 24: -0.14172650 / -0.05923417). K1, K2, the
  sympy checks (18 / 18 PASS), the bound values c (h2n2_bounds_*.json) and the Lean compile had also been read. No
  graded eigenvalue other than D1's timing case had been computed.
