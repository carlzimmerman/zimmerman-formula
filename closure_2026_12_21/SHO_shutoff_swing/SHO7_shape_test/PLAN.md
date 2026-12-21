# SHO7 plan for test M1 (written before any fit to real data; not edited afterwards)

Governing files: FROZEN_CRITERIA.md, ADDENDUM_A1.md, ADDENDUM_A2.md (section M1). Information only. kappa = 1/2 is FITTED
and stays FITTED whatever this lane finds.

**What was known beforehand (not blind).** The published galaxy relation is this family at a = 1 with a0 about 1.2e-10 m/s^2
for mass-to-light 0.5. At exactly those values T is -0.19 dex (canonical) and -0.27 (alt). R1 can hold only if the
free-shape fit moves a to about 0.6 to 0.8. No free-shape number was computed by this lane before this file.

## Data
Raw SPARC mass models, `real_research/data/sparc_data/*_rotmod.dat` (R, Vobs, errV, Vgas, Vdisk, Vbul) and the galaxy table
`real_research/data/SPARC_Lelli2016c.mrt` (distance, inclination, their errors, quality). Checksums go in the results file.
Cuts: quality 1 or 2, inclination >= 30 deg, errV/Vobs <= 0.10, R > 0, baryonic pull > 0 at the prior centre.

## Model and likelihood
gN = (Vgas|Vgas| + Yd Vdisk^2 + Yb Vbul^2)/R; g = gN nu(gN/a0); V_pred = sqrt(g R) sin(i)/sin(i0).
Distance scales R by d and every V_bar^2 by d, so gN does not move and V_pred goes as sqrt(d).
Four nuisances per galaxy, each with its own prior:

| nuisance | prior |
|---|---|
| Yd | log-normal, centre 0.5, width 0.10 dex |
| Yb | log-normal, centre 1.4 x the disc centre (0.7), width 0.10 dex |
| distance | log-normal, centre and relative width from the table |
| inclination | Gaussian, centre and width from the table |

Error per point: sigma^2 = errV^2 + (f Vobs)^2. The fractional floor f is one common number, fitted together with a and a0.
Per galaxy the nuisances are integrated out by the Laplace method (Gauss-Newton minimum plus the log-determinant).
Global parameters: a in [0.05, 2], log10 a0 in [-10.6, -9.5], f in [0.01, 0.15], flat priors. Point estimate: maximum of the
marginal likelihood. The algebraic relation is used for discs (not the exact field), and external fields are ignored;
neither is in the budget, and this is said in the result.

## Errors
- Statistical: bootstrap over whole galaxies, 2000 resamples on a stored grid of per-galaxy likelihoods, half the 16 to 84
  per cent range of T. Monte Carlo error on sigma about 2 per cent. Resamples at a grid edge are counted and reported.
- Systematic, the frozen budget: (i) mass-to-light centre, |T(0.6) - T(0.5)|, full shift taken as one sigma;
  (ii) error floor, the larger |shift| of T from the baseline among E2 = 5 km/s absolute floor and E3 = no floor (table
  errors only). Added in quadrature. T is quoted at the baseline (0.5, fitted f).
- Reported beside it, not in the frozen budget: bulge galaxies removed; flow distances (method 1) rescaled from H0 = 73
  to 67.4; quality 1 only; inner points (R below 1 kpc) removed; one galaxy left out at a time.
- sigma_T^2 = stat^2 + sys^2.

## Test
T = log10[a0/(c sqrt(G rho))] - log10[sqrt(30/pi^3) a^(3/2)], per footing, never pooled.
rho_crit from H0 = 67.4; canonical 0.6847 rho_crit, alt rho_crit. Check: kappa = 1/2 gives 9.36e-11 and 1.131e-10.
Words as frozen: HOLDS if |T| < 2 sigma_T and sigma_T <= 0.05; FAILS if |T| >= 3 sigma_T; else UNDECIDED.
Added restriction (lane brief): if the systematic part alone exceeds 0.05 dex the word is UNDECIDED whatever T is. If this
restriction changes the word, both are stated. The two footings may get different words; both then go on the first line.

## Degeneracy
A grid over a, log10 a0 and the disc mass-to-light centre (0.3 to 0.9, flat) gives the three correlations and the result
with that centre free.

## Mocks
Same galaxies, radii and table errors. Nuisances drawn from the priors, truth curves from the family, noise errV plus a 6 per
cent fractional part. Truths: A: a = 1, a0 = 1.2e-10. B: a = 0.637, a0 = 9.36e-11 (R1 true, canonical). Noise white (W) or
correlated along radius within a galaxy, AR(1) with coefficient 0.7 per point (C). 100 mocks for each of the four cases.
Pass: |mean - truth| of a and of log10 a0 below 1 sigma of a single mock in all four; the shift is also given in units of
its Monte Carlo error, and any bias found is quoted. Coverage: the mock scatter is compared with the bootstrap error.
Mutation: R1 with exponent 1/2 in place of 3/2, on mocks B, must give a mean T away from zero by more than 5 Monte Carlo
errors and more than 2 single-mock sigma, while the right exponent does not.

## Independent checks
1. Profile likelihood (no log-determinant) on the same grid.
2. Binned route: nuisances not fitted; median log g_obs in bins of log gN, galaxy-bootstrap errors, least squares for
   (a, a0); its bias is measured on mocks made at the main fit's values and removed.
3. Per-galaxy minimum checked against scipy least_squares on 40 random (galaxy, a, a0) cases; Laplace against direct
   integration by sampling for 10 cases.

## Second families (same likelihood, bootstrap and systematic shifts)
F2 (d in [0.3, 4]), F3 (n in [0.4, 6]; kappa = 0 for n <= 2, T = +infinity), F4 (X in [1, 300], log grid; above it is taken
as no end seen). Delta by numerical integration, checked on F1. For F3 the test is whether n > 2 is reachable: FAILS if
n = 2 is more than 3 sigma above the fit, statistical and systematic together. If X or T is unbounded on one side: UNDECIDED.

## Shape-free bound
Per galaxy, average 1 - gN/g_obs in bins of 0.2 dex in g_obs, galaxy-bootstrap errors. The data constrain a bin if at least
5 galaxies enter and 1 - mu is above zero by 2 sigma with the shift from mass-to-light centre 0.5 to 0.6 added in quadrature.
x_max is the top of the last bin of the unbroken run of such bins. Delta(x < x_max) = 2 Int g(1 - gN/g) dg / a0^2; the
part below the first bin is left out (this only weakens the bound). Bound on kappa with bootstrap 95 per cent upper value, at
the a0 of the main fit, for centres 0.5 and 0.6.
