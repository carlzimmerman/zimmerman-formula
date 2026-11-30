# NLX1 amendments (POST HOC, kept apart from the frozen criteria)

Written by Claude (Opus) on a proposal from Gemini's Neon; not Neon's work. kappa = 1/2 and 5.41 FITTED. Adopts nothing.

- A1 (script fix after the first run; reporting only, no gate). The first run's T1 diagnostic "stated law monotone"
  tested y(1 - nu(y)) over the whole grid, including y < 1/2, where the function is negative and has no physical
  root. It printed False. The check now runs on the branch y >= 1/2 (True) and reports the maximum of f below 1/2
  (-0.00036). The first run's outputs were overwritten. No word and no graded number changed: T0, T2 and T4 are
  identical, and T1's word comes from the trace argument, not from this flag.
- A2 (observation after the numbers, not a gate). g_* = 2.944e-10 m/s^2 is the same on both footings because
  g_* = c |psi_bar_dot| / 2 does not contain a0. The difference between the footings is only g_*/a0. Likewise the
  wide-binary x = 0 radii (3.41 / 8.62 kau) are identical across footings.
- A3 (observation). In reading R_h the restoring function nu_A = 1/(1+y) is the AQUAL-side function of the law. A
  candidate built on it would still need T0's h^{mn} change and would still have rho_NL = 0 on FRW (T3 point 1). It is
  not proposed here.
