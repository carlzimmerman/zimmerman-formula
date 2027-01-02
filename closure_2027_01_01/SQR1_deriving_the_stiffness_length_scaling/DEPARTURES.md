# SQR1 departures

**D1 (operational, written before any number of this lane was computed).** Details the frozen page left open, fixed in
`sqr1.py` before its first run:
- (a1) "the first radius going out where the mean |g| falls to a0/10" skips the body's centre, where |g| also goes to
  zero: radii beyond 1 kpc in the Milky Way, beyond 0.5 R in the spherical bodies, beyond 0.5 R_h in the satellites.
  A satellite where the total field never falls to a0/10 beyond 0.5 R_h takes the host's v_Q^2 (the host reading).
- (b1) satellites: the satellite's own depth at its centre is taken with the external-field pull g_lo (finite, with its
  Newtonian tail nu_e G M/r beyond the grid), since the isolated law's depth has no finite value.
- (b3) satellites: the least curvature at r = R_h is taken from the angle-mean field, kappa = (g_s/R_h + g_ext/d)/g_tot,
  g_tot = sqrt(g_ext^2 + g_s^2) (the self and host tangential Hessians added; the host's curvature 1/d).
- Route constants: q is computed as l_route / r_M (not l/(eps_M r_M)); the one constant C absorbs eps_M, so no PASS or
  FAIL changes. In the satellites each route's length is multiplied by eps_M / C, so that it meets eps_M r_M on the median
  of the test set.
- Hessian in the Milky Way by centred differences of ODF1's Field: steps 0.25 kpc in R, 0.05 kpc in z.
