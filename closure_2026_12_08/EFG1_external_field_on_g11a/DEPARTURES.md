# EFG1 departures from the frozen criteria

- **D1 (a bug the controls caught, fixed before any harness number).** The first run stopped at K1c (Gauss-Legendre vs
  adaptive quadrature, 3.5e-8 against the 1e-8 line) and K2 (Newtonian limit at g_ext = 1e3 a0, |M_eff / M_b - 1| = 47).
  Cause: the mu integral of nu(s) (y_i - e mu) carries the uniform part e mu nu_e, which integrates to zero but cancels
  catastrophically in floating point when y_i << e (large x). Fix: that part is removed analytically and
  nu(s) - nu_e is written in a cancellation-free form (`efg1_core._integrand`). The formula is unchanged. After the fix
  K1c reads 2e-14 and K2 6.7e-4. The first run's log is kept as `run_main_FIRST_ATTEMPT_cancellation.txt`; it had
  printed no harness number.
- **D2 (K1b wording).** The criteria name "a Gaussian slab in an external field along its normal". The test uses
  surface density equal to the external Newtonian field (Sig = e), so the total Newtonian field keeps one sign and nu
  stays finite. With a sign change of g_N inside the slab the finite-difference derivative of nu(|g_N|) g_N ~ |g_N|^(1/2)
  is singular, and the test would measure the difference scheme, not the solver.
