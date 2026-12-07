# SDC1 departure D-pre (committed alone, before any SPARC number)

First run stopped at control C3: with g_obs = g_bar the recipe gave Sigma = 0.035 / 0.075 Msun/pc^2, not 0. Cause: the
frozen recipe locates r_t by interpolating log g_bar linearly in r, but interpolates g_obs linearly in r, so g_obs(r_t) is
not g_bar(r_t) even when the curves are equal. C1 and C2 passed (C2 rel 2.6e-4 / 4.6e-4).
Change: g_obs is interpolated the same way as g_bar (log g linear in r, same fraction f between the bracketing points),
and Sigma = (g_obs(r_t) - g_bar(r_t))/(pi G) with g_bar(r_t) = a0. Nothing else changes. No SPARC galaxy was read.
