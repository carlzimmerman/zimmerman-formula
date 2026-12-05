# G9H1 departures from FROZEN_CRITERIA.md (ff06e7db24), append-only

- **C1 (compute note, coordinator's update).** Free disk was 165 GB (decimal) at 15:18 UTC, probably a staged macOS
  update, not a lane. The disk floor is 157 GB free (not 170), and F/work/ stays under 0.5 GB (not 1 GB). Checked
  before each heavy step; below 157 GB the lane pauses and reports. F/work/ is not git-ignored in this repository, so
  this lane writes no work/ folder at all; every output is small and committed by explicit path.
- **D1 (part II, implementation, after a development run; committed before the graded run).** A `--quick` development
  run of `g9h1_star.py` (6 impact parameters; output kept as `g9h1_star_quick.out` / `.json`, NOT graded) showed three
  code faults, fixed without changing any criterion, threshold or check:
  (a) at w = 369 km/s the rays never reached the star (solver stop: the affine parameter ~1e11 could not resolve the
  step at the surface); the rays are now integrated in three segments (in to 200 R, the near zone, out), the affine
  parameter reset at each joint;
  (b) the geodesic right-hand side used the TOV formula for nu' while Q used the nu spline, so |Q - 1| measured that
  mismatch (1.6e-7) rather than the khronon; nu' and lam' are now the derivatives of the same splines;
  (c) the |a| residual differenced the dense-output interpolant, whose noise does not fall with the step (1e-4 to
  6e-3 relative, measured); u^r at s +- h, s +- 2h now comes from fresh short integrations (rtol 1e-13) started at the
  sampled state, with h = 1e-5 r / |u|, 30 samples per segment, and stencils straddling the surface (where lam' and
  nu'' jump) are skipped. On one test ray (Gamma 3, C 0.15, w 369 km/s, b = 0.1 b_cap) |a| r^2 / M fell as h fell:
  9e-6, 3e-6, 7e-7, 2.4e-9 at h = 1e-2, 1e-3, 1e-4, 1e-5 r / |u| (truncation-limited).
- **D2 (part II, after graded run 1; committed alone before run 2).** Run 1 (06ad1bb45f, kept as `g9h1_star.out`
  / `.json`) FAILED KA1_Q (max |Q - 1| 1.7e-7) and KA1_a (max |a| r^2 / M 7.8e-7) against the frozen 1e-8. Run 1's
  words stand as its record. Diagnosis on Gamma 3, C 0.15, w 0.01 c:
  (a) |Q - 1| is the integrator's constraint drift: at rtol 2.3e-14, atol 1e-16 r it falls from 1.7e-7 to 3e-11 to
  2e-10 on the same rays;
  (b) the worst |a| sits at r / R = 0.99966: a Gamma = 3 polytrope has rho_0 ~ (R - r)^(1/2) at the surface, so
  lam' ~ rho is not differentiable there and a 4th-order difference does not converge; this is the metric's own
  non-analytic point, not a khronon property.
  Run 2 (`--run2`, outputs `g9h1_star_run2.*`): ray tolerance rtol 2.3e-14, atol 1e-16 r; |a| stencils whose points
  lie within 1e-3 R of the surface are skipped. Thresholds unchanged. RESULT reports run 1's FAIL first and reads
  the word from run 2 with this departure stated; if run 2 also fails, the word is STANDS AS ASSUMED as frozen.
