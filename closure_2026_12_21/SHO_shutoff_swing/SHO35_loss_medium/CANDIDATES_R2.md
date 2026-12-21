# SHO35 rounds 2 to 5: one premise changed at a time (written before sho35.py was run; they answer the expected outcome of round 1)

| round | id | parent | premise changed | question |
|---|---|---|---|---|
| 2 | M1a | M1 | carriers have no common age: they are renewed at random at a constant rate (exponential ages, mean 1) | p = Int e^-t x/(1+tx) dt: no level |
| 2 | M1b | M1 | ages spread, any distribution with mean 1; gamma distribution of shape k (k = infinity is M1) | is the pull always larger than x/(1+x)? |
| 2 | M7a | M7 | destruction only by meeting another carrier, not by the total pull; finite capacity A | p^2 = y(1 - p/A): level free |
| 2 | M7b | M7 | rates r, d made of c only (d = 1/c): is the medium settled today? | settling time c/(a0 x) |
| 2 | M9a | M9 | no end term, t = 0 | impossible for n >= 2? |
| 3 | M3a | M3 | the dilation symmetry holds in D = 2 (layers confined to a sheet) or the loss is smooth (odd) | loss x or x^3; slope of mass against speed 2D - 2 for power D - 1 |
| 3 | M3b | M3 | many layers added; next terms of the layer law left free | thin-layer theorem with the power supplied by the symmetry |
| 3 | M9b | M9 | end term allowed | what must each layer's energy be? |
| 4 | M8a | M8 | finite number N of implicit steps, each the minimum of \|P - P_prev\|^2/2 + \|P\|^3/(3N) | N = 1: p + p^2 = x, a true action (SHO14 C9). N -> infinity: x/(1+x) |
| 4 | M4a | M4 | T is the age: a0 at redshift 1 | a0 ~ 1/age |
| 5 | M3c | M3b | "many layers" dropped: one step only | p + p^2 = x if the loss is taken at the output, p = x - x^2 (falls: unhealthy) if at the input |

## Test on rotation curves, fixed now

Two one-parameter families lead away from the adopted law with the weak-field law kept:
- spread in depth, gamma shape k = 1, 2, 4, infinity (M1a, M1b);
- number of steps N = 1, 2, 4, 16, infinity (M8a).

Data and likelihood of SHO7 (149 SPARC galaxies, imported read-only, mass-to-light centre 0.5; repeated at 0.4 and 0.6). a0 and the error floor are refitted for each law.
Statistic: D = -2lnL(law) minus -2lnL(adopted), error = scatter of the per-galaxy differences times sqrt(number of galaxies), at each law's own best fit.
- REFUSED: D > 3 errors at all three centres. DISFAVOURED: D > 2 errors at the centre 0.5. Otherwise NOT SEPARATED.
- The stated prediction of the layer medium: spread zero, N infinite. The number quoted: extra pull at g_N = 10 a0 for each law.

A law that is not separated is not confirmed.
