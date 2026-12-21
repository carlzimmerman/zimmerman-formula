# SHO27 candidates, round 1

Written before any script number. Not blind: the results in PRIOR.md, the window and the numbers of SHO1 and SHO2 were known.

**Units.** x = g/a0, energies in a0^2/(8 pi G). p(x) = extra pull, G = Int_0^x p, adopted p = x/(1+x), 2G = 2[x - ln(1+x)]. A medium is given by its
pressure P(m, x), with m the clock's rate (chemical potential). Charge density n = dP/dm, energy = m n - P. Law sector alone: P = 2G(x) - V, with
V = 8 pi/kappa^2 the dark energy. D(m) >= 0 is the dust pressure, D = K (m - m0)^2 above m0 and 0 below, K large (the action's K(Q) term).
Window: kappa 0.47 to 0.71, V 49.9 to 113.8. Alt value = canonical value times sqrt(0.685).

**Rules of coexistence.** Equal m, equal P, and at a wall equal x (field along the wall) or equal flux (field through it). The phase with the larger P wins.
Temperature is zero except where stated.

| id | type | P | free numbers | coexistence condition | cheapest kill |
|---|---|---|---|---|---|
| A1 | double well, order parameter s | S(s)[2G - V] + (1 - S(s)) D(m) - lam s^2(1-s)^2, S(0)=0, S(1)=1 | V, K, m0, lam | 2G(X) - V = D(m); with little dust 2G(X) = V | does X fix V? which side is the law on? |
| A2 | van der Waals / Maxwell: dense liquid (cold) and dilute gas (vacuum) | envelope of -V + 2G and -V + 2G + n_l(m - m0) | V, n_l, m0, mean charge | equal P at m = m0; both phases at pressure -V | is V in the condition? |
| A3 | two fluids with exchange | -V + 2G + D(m), charge moves until rho_c = r rho_DE | V, r, rate | equal chemical potential: rho_c/rho_DE = r | ratio against redshift |
| A4 | one function, Chaplygin-like | -{[V^2 (1 - m^2/m0^2)]^(3/4) + x^3}^(2/3), including the Newtonian -x^2 | V, m0, charge | none; both ends in one root | the x^3 coefficient fixes V; sound speed |
| A5 | cold density in the law's scale | -V + 2 a^2 G(x/a), a^2 = q1 + q2 n | V, q1, q2 | a0 follows the local cold density | a0 against redshift and place |
| A6 | own: the vacuum is a medium at its spinodal | P(m + b Y), Y = x^2. At a spinodal P has a 3/2 power, so Y^(3/2) = x^3, the deep law | V, curvature of the energy, b | vacuum at the end of the stable branch | sign of the 3/2 power on the stable branch |

A6 by hand: energy e(n), m = e'(n), spinodal e'' = 0. Then P = -V + n_s d +- (2/3) sqrt(2/abs(e''')) abs(d)^(3/2). The linear term would remove
the Newtonian x^2. I have not yet worked out which sign the stable branch takes.

**For each:** kappa or free; stability (dn/dm > 0, p not falling, 0 < 2p' < 2); expansion with the measured shares as inputs; the cold component in a galaxy.

A4's static part is SHO19 C3 again; I count it, as a repeat, because the dust end is new.
