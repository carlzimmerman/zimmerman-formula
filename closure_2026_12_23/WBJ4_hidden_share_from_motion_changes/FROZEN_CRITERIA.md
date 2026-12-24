# WBJ4 frozen criteria: do our wide pairs' motions change between DR3 and DR4 as often as the hidden stars we assume would make them?

Written 2026-12-23, committed alone, before any program of this lane. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED.

## 1. Question

A hidden star that goes round in less than a few decades bends its host's path, so the motion Gaia measures over 34 months (DR3) differs from that over 66 months (DR4). WBJ1 assumes that 0.179 of our pairs hide a star drawn from a published population. How often should the motions then change, and how often do they?

**Seen before:** DR4PMA1: 1.2 per cent of U's stars change by more than 3 of its calibrated errors (S > 3), 9.4 per cent in the field; 170 of 7,416 pairs. WBJ2: 6.4 and 7.9 per cent of R's near and far pairs change by more than 3 stated errors, with a typical change 1.33 times the stated error. Not seen: what the assumed population predicts.

## 2. Measure

Per pair: D = (motion of star 1 minus star 2 in DR3) minus the same in DR4; DR3's frame corrected for bright stars (Cantat-Gaudin and Brandt 2021); error = DR3's minus DR4's covariance, both stars added, times a factor k^2 in five bins of the fainter star's magnitude, set so that the median of D^2 over its error is that of pure noise. **P_obs** = share of pairs with D^2 above 11.83 (3 errors).
Prediction for a pair with a hidden star: TRIP1's population, the light centre's path sampled at 20 even times over each span and fitted with a straight line, the pair's own distance and errors, noise added: **P_hid** = share above the same line. With 0.27 per cent for pure noise: share f = (P_obs - 0.0027) / (P_hid - 0.0027). Noise with long tails can only raise P_obs, so **f is an upper limit on the share of this population.** Errors: binomial, and half the change of f when the line is 4 errors.

## 3. Words, U and R apart

- **FEWER THAN ASSUMED:** f + 2 errors below 0.179. The hidden stars left in our pairs are not the published mix; those that move fast enough to be seen have been cut out.
- **AS MANY AS ASSUMED:** 0.179 within 2 errors.
- **MORE:** f - 2 errors above 0.179 (an upper limit, so this only says that the limit does not bite).

Rows: line at 4 and at 5 errors; k by colour as well; inner orbits spread evenly in log period from 1 day (kinder to short ones); all hidden stars dark (no light of their own, so the light centre follows the host).

**Shown, no vote:** the same for stars in the field of U; the median value of U and R with the changed pairs left out; what is left of TRIP1's kicks when only those are kept that this test cannot see (periods too long), and the share-by-share effect of these on WBJ1's Newton value.

## 4. Checks

K1: for U, the pairs with S_pair > 3 of DR4PMA1 are recovered to 80 per cent by D above 3 errors. K2: pure noise put through the same code gives 0.27 +- 0.1 per cent. K3, sabotage: hidden stars put into 17.9 per cent of the pairs' own real D values are read back as f above by 0.179 +- 0.03.

## 5. My guess

FEWER THAN ASSUMED in both (0.7), f about 0.05 to 0.10.
