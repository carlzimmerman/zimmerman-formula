# RBS1 ADDENDUM A1: do the companions' speeds fall with distance like in a halo, or stay level like under the law?

2026-12-22. Committed alone, before its script. Partly post hoc: the first run (rbs1.out) had shown the speeds in four rings between 30 and 300 kpc (red falling by 18 per cent, blue by 13, the law's own fall 3) and a quick look had shown the number slope steepening a little (red 2.0 to 2.2, blue 1.9 to 2.5). **Not seen:** any speed beyond 300 kpc, any model fit, any halo prediction.
Information only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**Data.** The lone hosts of the criteria (log 10.9 to 11.3), red and blue, same weights. Eleven ring edges: 30, 50, 75, 100, 130, 165, 205, 250, 300, 370, 450 kpc (beyond that a companion has not had time for one crossing). In each ring its own s and floor share; covariance of ln s from 400 draws of hosts.
**Number profile** n(r) ~ (r/b)^-a1 (1 + r/b)^(a1 - a2), fitted to the ring counts less floor, per colour, and used by both models.
**Two models, two free numbers each,** isotropic companions, Jeans equation, averaged over the pairs' own radii and star masses:
- **Law:** point mass N M*, and an outside pull e between 0 and 0.03 a0 (g = law(b + b_e) - law(b_e), law(b_e) = e a0), which makes the speeds fall far out. A point mass is the kindest case: spread-out gas would make them rise.
- **Halo:** stars M* plus an NFW halo M200 = M0 (M*/10^11)^1.4, concentration of Dutton and Maccio 2014 times a factor between 0.6 and 1.6. Newton.
Fit per colour by chi-square on ln s; D = chi-square(law) - chi-square(halo).

**Word, per footing and colour, and for both colours summed:** HALO SHAPE if D > 9, LAW SHAPE if D < -9, else CANNOT TELL. A model whose own p is below 0.01 is marked BAD FIT. **FRAGILE** if the word changes with: a constant beta free between -0.5 and 0.5 in both models; one-number versions (e = 0; factor 1); single power law for n(r); rings only to 300 kpc; floor shape from 500 to 1000 kpc.
**Twins:** 40 mocks each from the law's and the halo's best fit to the real speeds: each must give the right sign of the mean D. The share that reads the right word is printed as the power.
Expected: red HALO SHAPE 0.5, CANNOT TELL 0.45; blue CANNOT TELL 0.85.
**May be said:** HALO SHAPE: how the speeds run with distance favours an ordinary halo over the law at equal freedom. LAW SHAPE: the reverse. The blind program does not cover this addendum.
