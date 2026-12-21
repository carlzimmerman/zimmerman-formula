# SHO23 plan: kappa measured with the true field of a flat disc (written before this lane computed any a0; not edited afterwards)

Governing files: FROZEN_CRITERIA.md, ADDENDUM_A7.md. Information only. kappa = 1/2 is FITTED and stays FITTED whatever comes out.

**Not blind.** Known beforehand: SHO15's values (canonical 0.533, alt 0.441; route A 0.499, route B 0.548; ladder 0.567 against flow 0.343 in route A), its
trial of a Kuzmin shortcut for the disc (A +10.8 %, B -15.0 %), and the record's exact-field solutions (QX8, QMD1, HLZ1): the true
pull is below the round relation inside about 2 disc scale lengths and up to 2 % above it far out. So I expect route B to rise and route A to
move little. The register holds no kappa measured with a disc solution; QX8 fitted mass-to-light at fixed a0. To keep the comparison clean the estimators, cuts,
priors and combination are SHO15's, and only the field changes. No choice below is made or altered by which value lies nearer to 1/2.

## 1. Field equation
The adopted action's static weak-field limit is the NON-LINEAR Poisson equation div[mu(|grad Phi|/a0) grad Phi] = 4 pi G rho with mu = x/(1+x)
(QX17 RESULT, row "static, weak"; QX8 criteria: other static terms below 4e-4). That is the baseline. The QUASI-LINEAR equation lap Phi = div[nu(|g_N|/a0) g_N]
is solved too. It is not what the adopted action gives; its full shift is one item of the budget. Isolated galaxies.

## 2. Solver (own code, not the record's)
- Axisymmetric finite volumes in (ln r, theta), upper half only, theta cells crowded towards the plane; r from 0.02 R_first to 300 R_last;
  Phi = 0 on the outer sphere, no flux through axis, plane and inner sphere. Grid 160 x 48.
- Frozen-coefficient iteration with step 2/3 (contraction 1/3 at both limits of mu), sparse direct solve, to a relative residual of 1e-6.
- Controls and pass lines: point mass and Plummer sphere against g = nu g_N, largest error 2e-3 and 2e-3; Kuzmin disc of zero thickness
  against its closed form g = nu(|g_N|/a0) g_N (exact for both equations), largest error 1 per cent in g between 0.5 and 8 lengths, at two depths; residual of every solve;
  grid doubling to 320 x 96 on 12 galaxies (every 13th), median |change of T| 0.002 dex and 95th percentile 0.01 dex; agreement with the
  record's independent-run QX8 tables, median difference below 0.01 dex.

## 3. Mass model of each galaxy (a full solution for each, no table over shapes)
- Stars: tabulated surface brightness, log-interpolated, held inside the first radius, exponential with the catalogue length outside; exp(-|z|/z_d), z_d = 0.196 R_d^0.633 kpc.
- Gas: rings between the geometric midpoints of the radii, non-negative weights fitted to the tabulated V_gas |V_gas| with a weak smoothness term
  (second differences, strength 0.03 of the data scale); the last ring continues as an exponential with the gas length of SHO15. sech^2(z/z_g), z_g = 0.3 kpc.
- Bulge: spherical, from V_bul.
- T = log10[g_disc / (nu(g_N/a0) g_N)] at the data radii, both from the same grid, so errors of the mass model enter at second order. The prediction is the tabulated g_N
  in the round relation times 10^T.
- T is computed at disc mass-to-light 0.2, 0.32, 0.5, 0.8, 1.28 (bulge 1.4 times that) and a0 = 0.4, 0.6, 0.9, 1.35, 2.025 e-10, and represented per point by a cubic
  polynomial in both logarithms, arguments held at the ends of the range. Exact scaling used: masses and a0 multiplied by one factor leave T unchanged, so a gas factor q means
  T(U/q, a0/q); a distance change leaves g_N and T unchanged when thickness scales with it.
- Points are dropped, from every fit including the round one used for comparison, where a node gives an outward pull, or where |T| > 0.3 dex at the node (0.5, 0.9e-10):
  the centres of discs, where the radial Newtonian pull nearly vanishes. The rule uses no observed speed. The number is reported.
- Control: polynomial against direct solutions at (0.4, 1.1e-10) and (0.63, 0.75e-10) on the 12 galaxies: 95th percentile below 0.005 dex.

## 4. Data, footings, samples
As SHO15 sections 1 to 5: 175 SPARC files, quality 1 or 2, inclination >= 30 deg, H0 = 67.4, Omega_L = 0.6847, flow distances times 73/67.4. Footings never pooled.
- Route A (question a): outer points of gas-dominated galaxies (gas share >= 0.6, gN < 3e-11, outer half, >= 3 points), no nuisance fitted, extra scatter fitted.
- Route B (question b): whole sample, errV/V <= 0.10, four nuisances per galaxy (disc and bulge mass-to-light 0.10 dex, distance and inclination from the table) integrated out,
  fractional error floor fitted. T follows the disc mass-to-light nuisance.
- SHO15's failed control: its error floor was a fraction of the OBSERVED speed, which gives low-scattered points more weight. Here the floor is a fraction of the FITTED speed from the start.

## 5. Errors
Statistical: 2000 resamples of whole galaxies, the same draw for both routes. Systematic items, by refitting:
- as SHO15 section 7, same sizes: stellar mass-to-light, helium and metals, gas flux, molecular gas, distance scale, inclination, pressure support, error model, quality cut,
  external field. The law-shape item is refitted with T of that law.
- SHO15's item "disc geometry" is removed (the field is now in the centre) and replaced by what is left of it: star thickness x 2 and x 0.5 (half the difference),
  gas thickness x 2 and x 0.5 (half the difference), gas rings without the smoothness term (full shift), quasi-linear equation (full shift). Thickness and rings: T differences
  solved at U = 0.5 and a0 = 0.6 and 1.35e-10, linear in ln a0.
- New item "distance method": full shift from all galaxies to ladder distances only (methods 2, 3, 5), counted whether or not the split is significant.
Beside, planned now: total if route B may not pull a common mass-to-light error back (19 % for 20 %, SHO15 section 6b).

## 6. Final number
SHO15 section 8 unchanged: minimum-variance weight of A between 0 and 1 from statistical plus systematic covariance, error multiplied by the pull if above one,
kappa per footing, 68 and 95 per cent windows. NOT EVALUABLE if the systematic part exceeds 50 per cent, or a solver or mock control fails.

## 7. Ladder against flow
For both routes, before (T = 0) and after the disc correction:
- difference of ln a0; its error by resampling within each group; chance by 5000 random relabellings of the galaxies (two-sided);
- whether a few galaxies make it: remove, in the order that shrinks the gap most, 1, 2, 3, 4, 5 galaxies and give the gap; the same greedy removal on
  200 random relabellings that have a gap at least as large, to see if this split is more fragile than chance ones. "Explained by a handful" = at most 3 removals bring the gap within its own error;
- the common factor on flow distances that would close it, and the difference of the two groups in distance and depth (gN).

## 8. Mocks, blind
Galaxies with the real radii, errors and priors. Speeds come from a DIRECT solution of the non-linear equation for each galaxy at its drawn disc mass-to-light and the hidden a0, not
from the polynomial. Three hidden a0 drawn by the operating system's random source between 0.75 and 1.5 e-10 in the logarithm, written to a sealed file whose hash
goes in the output; 12 mocks each. The analysis step sees only the speeds; a third step opens the file. Noise as SHO15 (errV plus 6 per cent, correlated 0.7 per point).
Pass: |mean ln a0 - truth|, pooled over the 36 mocks, below one third of the real statistical error, for both routes. Shifts per hidden value are printed.
Mutation (first argument MUTATE): the same mocks analysed (m1) with the round relation and (m2) without the helium factor. The control must fail for each, in at least one route.

## 9. Closed forms
0.505, 0.55, 0.59, 0.713, 0.756 on record are placed against the new windows, per footing, together with the share of SHO15's fixed set of 1179 forms inside each window.
A form inside the window is chance until it is derived; none of them can be confirmed by this measurement.

## 10. Processes
At most 3 processes. Idealised exponential discs (depth and thickness) give a printed table of the correction to the circular speed; it is not used in the fit.
