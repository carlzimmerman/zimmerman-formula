# SHO4 plan: can data see an end of the law? (written before any lane number)

Information only. kappa = 1/2 is FITTED. Footings a0 = 9.3603e-11 (canonical) and 1.1312e-10 m/s^2 (alt), never pooled.
Known beforehand (not blind): the record says SPARC reaches 62 a0 with 12 points above 30 and is insensitive to the tail
(K090, k02). One SPARC file (NGC 7814) was looked at to learn the column layout. Table headers were read.

## Law and alternatives
x = g/a0 (total pull), y = g_N/a0 (pull of the baryons), x mu(x) = y.
- Null: X = infinity, 1 - mu = 1/(1+x) everywhere. The extra pull is a0 x/(1+x), a fraction 1/x of g_N.
- Sharp: 1 - mu = 1/(1+x) for x < X, 0 above. mu jumps at X, so x stays at X while y goes from X^2/(1+X) to X, then x = y.
- Smooth: 1 - mu = exp(-(x/X)^2)/(1+x).
- X = 28, 40, 54, 61 are quoted; a grid from 8 to 100 locates the best X.

## SPARC statistic
- 175 raw mass models. Keep points with r > 0, V > 0, and galaxies with quality flag 1 or 2, inclination >= 30 deg, 5 or more
  points. Fit galaxies with at least one point where g_obs or g_N (disc 0.5, bulge 0.7) exceeds 5 a0; the others cannot
  feel X on this grid.
- Per galaxy, for each X, minimise chi^2 over: ln Upsilon_disc (centre 0.5), ln Upsilon_bulge (centre 0.7), a radial gradient
  of ln Upsilon_bulge, and one scale of the observed acceleration (distance and inclination together).
- Delta chi^2(X) = chi^2(X) - chi^2(infinity), summed over galaxies. Negative means an end is preferred.

## Systematic budget
| item | size |
|---|---|
| mass-to-light, disc and bulge | 0.11 dex each (0.25 in ln), independent per galaxy |
| bulge mass-to-light gradient | 0.20 in ln per decade of radius, pivot 1 kpc |
| distance | table error; acts on g_obs as 1/D |
| inclination | table error; acts on V as 1/sin i |
| non-circular motion, beam smearing, pressure | 5 km/s added in quadrature to each velocity error; 0 and 10 km/s as variants |
| misfit | each galaxy's errors multiplied by sqrt(chi^2/dof) of its best fit over X, if above 1 |
The algebraic relation x mu(x) = y is used for discs; the exact field differs near discs and that error is not in the budget.

## Mocks
Best-fit X = infinity curves per galaxy, with nuisances drawn from the priors around them, Gaussian velocity errors as above;
300 per footing and shape. (a) X = infinity truth gives the null spread of T = chi^2(inf) - min over X. (b) X = 54 truth
gives the forecast: median of chi^2(inf) - chi^2(54).

## Rule for "sees it"
A system sees the end only if the expected or measured preference is 3 sigma (Delta chi^2 >= 9) with the whole budget in,
and, for a measured preference, a mock probability below 0.0027. SPARC constrains X only if some X in 28 to 61 is disfavoured
or preferred by 9 with the budget in AND the mock forecast says that power is real. Otherwise: NOT EVALUABLE.

## Controls
- M1 (must recover): inject X = 28, all errors and priors shrunk by 50; the pipeline must return X within 10 % of 28 with
  Delta chi^2 >= 9.
- M2 (mutation): the same data analysed with the end removed from the model (every X behaves as infinity) must fail M1.
- C1: the sharp solution obeys x mu(x) = y off the jump; C2: Delta(X) = 2[X - ln(1+X)] recovered numerically.

## Forecast table (no fit)
For compact ellipticals, relic compact galaxies, lens galaxies, the inner Milky Way, globular clusters, stars near the Sun:
size, g/a0, signal 1/(1+X) of the total pull, precision today, precision needed for 3 sigma (a third of the signal),
and whether the adopted screening (about 22 pc) already removes the signal. Every number carries a source or the
word assumed. A linear forecast for one cold nuclear disc, with mass-to-light, two gradient terms and the
black-hole mass free, gives the velocity error per ring that reaches 3 sigma.
