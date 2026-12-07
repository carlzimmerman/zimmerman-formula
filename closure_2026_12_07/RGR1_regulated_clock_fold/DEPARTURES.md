# RGR1 departures (each committed alone before the number it governs)

## D1 (PRE-RESULT, before any RGR1 script exists): magnitudes for A-UV background (iii)

The frozen A-UV line compares band rates with max(H0, baseline) "at P9 with l at the ISL bound" but does not fix the
charge magnitude or M_theta of background (iii). Fixed now: |rho0| = 0.26 rho_crit (the same cold-dust scale as (ii)),
both signs, M_theta - 1 in {1e-6, 1e-3, 1, 10} (GDS1's far-field rows plus a strong-field row), mu_K = P9, l = 38.6 um.
The (iii) word is read per sign; a FAILS on rho0 < 0 is printed beside DOF1's statement that negative charge
(Qbar < 1) is excluded by I0 >= 0, which does not change the word.

Not blind: while copying KA3's target I read X14's printed C2 omega^2 (`classes.C2.omega2_Theta0`), whose large-k limit
is K rho0 M_theta (baseline K rho0 (M_theta - 1)); so for rho0 < 0 C2 raises the bounded band rate by
sqrt(M / (M - 1)). The rate is bounded in k either way. Expectation stated: (iii) rho0 < 0 may read FAILS under the
frozen line for small M - 1 or large M; rho0 > 0 POSITIVE UV.
