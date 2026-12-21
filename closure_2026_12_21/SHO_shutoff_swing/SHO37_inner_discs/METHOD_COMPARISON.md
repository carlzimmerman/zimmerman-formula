# SHO37: the published test (Chae 2022, ApJ 941, 55; arXiv:2207.11069 version 4, full text read) against SHO23 and this lane

The same data (SPARC), the same field equation (AQUAL, mu = x/(1+x)). Almost everything else differs.

| item | published | SHO23, route (b) | effect on A here (`s37_real.out`, `s37_pubreal.out`) |
|---|---|---|---|
| quantity | orthogonal distance of each point from the round relation in (log gbar, log gobs); inner and outer groups compared | likelihood of whole curves with and without the field term | **the difference that matters**, see RESULT.md section 4 |
| test of the field | the inner group lies lower than the outer one; simulated curves shown beside; no likelihood of field against round | -2 ln L, field minus round | the published figure of 6.9 sigma is "inner differs from outer", not "field preferred to round" |
| inner and outer | split by eye at the turn-over of each curve, median 2.6 disc lengths; 30 % of galaxies are all inner | split at two disc lengths, after the result | here a speed-based proxy (median 2.57 lengths, 24 % all inner) and a fixed 2.6 lengths |
| sample | 152 galaxies, 3097 points, quality 1 and 2, inclination >= 30 deg, UGC06787 dropped | 149, 2607 | here 152, 3095 |
| cut e_V/V <= 0.10 | none (469 points kept, mostly inner) | applied, on the observed speed | own estimator +0.03 to -0.45; removes low inner points |
| disc centres | kept | 112 of 3168 dropped | published type +0.79 to +0.76 |
| mass-to-light | 0.5 and 0.7 fixed; scatter only in the errors | free per galaxy, 0.10 dex prior | nuisances off: own +0.03 to -0.10 |
| distance, inclination | catalogue (H0 = 73), errors only | free per galaxy with priors, H0 = 67.4 | H0 = 73: no change |
| a0 | 1.2e-10 for the residuals | fitted (9.3e-11) | 1.2e-10: own +0.08 |
| external field | yes, one mean value (Newtonian 0.0061 a0) | isolated; 0.03 a0 as an item of the budget | none |
| gas | factor 1.33 in the data, 1.36 in the simulated galaxy; one smooth disc of length 2 R_d | 1.33; rings fitted to the tabulated V_gas | gas x1.07: -0.05 |
| galaxy model | smooth analytic discs (exponential, h_z = 0.08 R_d) and a Hernquist bulge | tabulated light profile, z_d = 0.196 R_d^0.633 | thickness: at most 0.08 |
| bulges | kept; a subsample without them gives the same | kept | no bulge: +0.10 |
| points | all independent and equal | independent, floor 6 % | here correlated noise and resampling of whole galaxies |

**Were the data first fitted with the round relation?** Not in the main published test: residuals use catalogue parameters. The subsample of 65 galaxies fitted with the field model used outer points only.
SHO23 and this lane fit the nuisances under each hypothesis (here for every A), so no hypothesis gets parameters tuned to the other. One indirect bias remains in all three: SPARC's bulge
decompositions and the choice of 0.5 and 0.7 were made without reference to the field equation, so none is known in this direction.

**Published numbers against this lane's version**

| | published | here |
|---|---|---|
| inner residual, dex | -0.031 +- 0.004 | -0.044 (median) |
| outer residual, dex | -0.010 +- 0.002 | -0.004 |
| difference | -0.021, about 5 sigma, points independent | -0.039 +- 0.014, 2.7 sigma, whole galaxies resampled |
| equation 6, sqrt(external field / a0), inner and outer | 0.155 and 0.078 | 0.13 and 0.03 |

So the published observation is reproduced. Its error shrinks threefold or more when points of one galaxy are taken as independent, and its reading changes once the round relation is put through the same procedure: noise and
the way "inner" is defined give the round relation itself a difference of -0.022.

Milgrom 2023 (arXiv:2310.14334, abstract only read): the round relation is the prediction of modified inertia for exactly circular orbits; motion out of the plane changes it.
