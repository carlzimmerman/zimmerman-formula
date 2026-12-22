# NWT32 CANDIDATES (written after the record check, before any stack, pair count or number of this lane)

Information only; adopts nothing; G11a stays FAILS; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 0. Record check (nothing here is this lane's result)

- NWT30: footprint randoms +0.14 (3.1 sigma) and +0.18 (5.4 sigma) Msun/pc^2 at 1.9 and 2.6 Mpc, not traced. Its levels to compare with (V8, n(z) behind each lens, no randoms): 1.014 1.027 1.045 1.009.
- KSY1: uniform points with a source within 1 arcmin, one per lens, nothing at 0.5 to 1.1 Mpc within +- 0.167. Its first set sat on real galaxies and showed their lensing: a trap to avoid here.
- KLG1: randoms on the Legacy shear mean +1.19 at 0.5 to 1.1 Mpc with point errors of 1.12: too coarse. RAW11: a mean ellipticity taken off per tile moves nothing at 0.5 to 1.1 Mpc (0.000 dex).
- FN4c: rules of list V8 and its count 259,166. Its match to the shear catalogue is no longer on disk and is redone here.
- No lane found that splits a random signal by sky, by mask, by pointing, by source bin or by catalogue.
- Not opened until the words are committed: scripts and cached files of NWT30. Read: its RESULT, WORDS, DEPARTURES, CANDIDATES and the printed list counts of its prep step.

## 1. An identity that fixes what the causes can be

For uniform points over a whole sky, holes and outside included, every source sees points on all sides alike, so its tangential part sums to zero: the mean random signal is exactly zero whatever the ellipticities, real mass
included. A signal can only come from sources that see points on one side only, near edges, holes and wherever the choice of points is uneven, times an ellipticity that knows about that direction, plus the noise of the finite sum. So:
- "points everywhere" (no condition at all) is a control of the code, not a better choice: lenses do not lie in holes;
- a better choice of points is one that copies the lenses' own selection on the sky more closely;
- real mass can enter only if the points kept are nearer to galaxies than the average place.

## 2. Estimator (fixed)

- Profile = sum w k e_t / sum w k^2, w = lensfit weight, k = 1 / critical density. k(z_l) is one number per lens: 4 pi G/c^2 D_l < D_ls / D_s > over the mix of the five SOM n(z), each weighted with the lensfit weight of its
  sources with Z_B > z_l + 0.2, zero for z_s < z_l. Sources: gold catalogue, w > 0, Z_B > z_l + 0.2. Flat, H0 70, Omega_m 0.2793.
- Proper distances, proper surface density. 15 rings, equal steps in log R, 0.03 to 3 Mpc. Offsets: dx = d(RA) cos(mid Dec), dy = d(Dec); e_t = -(e1 cos 2phi + e2 sin 2phi) with phi from the RA axis; the sign of e2 is whichever
  returns the signal of the bright galaxies in the inner rings (the wrong one returns zero), fixed there and never touched again.
- No multiplicative correction in the primary (as NWT30's F); the published one divided by its own bias column. m per bin (-0.009, -0.011, -0.015, 0.002, 0.007) printed beside.
- Beside it, no word: Omega_m 0.3; k from the point Z_B.
- Lens list: V8's rule from FN4c's text, own code; masses + 0.056; bins 8.5, 10.3, 10.6, 10.8, 11.0. Must return 259,166 within 0.5 per cent.
- Patches: KD cuts of the covered area, hemispheres apart, each patch at least 5 deg^2. Errors: delete-one-patch jackknife.

## 3. Part A word

Levels as NWT30 wrote them down: least squares of d = L x over the 12 rings with R >= 0.08 Mpc per bin, covariance of the difference with the measured correlation of the two cross shears as shared noise, iterated.
**AGREES** if all four levels lie within 0.03 of NWT30's four. Otherwise **DOES NOT AGREE**. MUTATE: ellipticities x 1.2.

## 4. Part B: order, statistic, predictions

Statistic S: the profile of the points in the three rings from 1.2 to 3 Mpc taken as one ring (sum over sum), points carrying the redshifts of all V8 lenses, 40 points per lens drawn, all errors from patches. Beside it the rings one
by one, and 0.5 to 1.2 Mpc. S in both hemispheres and, for the Legacy catalogue, once more.

Choices of points, in this order:
- **P1** near: a source of the catalogue within 1 arcmin (KSY1's rule; the base).
- **P2** ring normal: P1, and the count of all sources between 0.5 and 3 Mpc is 0.85 to 1.15 of the hemisphere's mean density times the full area.
- **P3** lens mask: P1, and the nearest bright-sample galaxy is not flagged `masked` and lies within 4 arcmin. This copies the lens selection.
- **P4** = P2 and P3.
- **P5** = P3 and farther from the outer edge of the footprint than the outer ring.
P3 is the best justified; P2, P4 and P5 may be used only if the lenses are cut the same way. A choice "removes" the signal if S falls below 2 sigma, S is at most half of P1's, and its error is at most 1.5 times P1's.

Splits (of P1 and of P3): north / south; distance to the outer edge (four classes); distance to a hole; distance from the nearest pointing centre (four classes); Z_B bin of the source; mean ellipticity taken off per pointing and
Z_B bin; number of bright-sample galaxies within 1 arcmin (0, 1, 2, 3 or more); points that follow the bright sample (a random galaxy plus a Gaussian step of 3 arcmin); cross shear and ellipticities rotated at random.
Beside each: the answer to a constant ellipticity (1,0) and (0,1), which shows how lopsided the rings are, and the stack of the star-image (PSF) ellipticity.

| cause | what it predicts |
|---|---|
| constant or per-pointing additive ellipticity | S = c1 T1 + c2 T2 with the measured c and lopsidedness T; gone with the mean per pointing removed; near edges only; opposite sign where the edge runs the other way |
| PSF leakage | S = alpha x PSF stack, alpha a few per cent; similar in all Z_B bins as an ellipticity, so growing like 1/k in the first bins |
| star haloes, holes | concentrated near holes, absent for points far from holes and in P3 |
| field edges | concentrated within one ring radius of the outer edge, gone in P5 |
| pointing pattern | changes with the distance from the pointing centre |
| real mass | rises with the number of galaxies near the point, zero for a uniform mix; zero for sources in front |
| noise | no pattern; north and south, DR4.1 and Legacy disagree |

Word, in this order:
1. S(P1) below 3 sigma in DR4.1: NOT SETTLED (there is nothing firm to explain), whatever the splits say, unless one of P2 to P5 also removes it by the rule above: FAULT OF THE POINTS.
2. FAULT OF THE POINTS if one of P2 to P5 removes it.
3. REAL MASS if points with no bright galaxy within 1 arcmin read below 2 sigma and the points that follow the bright sample read above P1. Guard: points without a galaxy lie in emptier places and read low by real mass alone. So S must
   also vanish when the classes by number of galaxies are mixed back in the proportions of the lens area; if it does not, the letter is reported and not claimed.
4. SYSTEMATIC, SUBTRACT IT if S is at least 3 sigma in both hemispheres, or in both catalogues, and none of 2 and 3 holds.
5. NOT SETTLED otherwise.

## 5. Controls

C1 C counter against a slow direct sum, 300 lenses, 1e-6. C2 a planted shear around the lenses returns within its error. C3 rotated ellipticities scatter as counted. C4 points everywhere give zero. C5 an added ellipticity of 5e-4 in the
north is recovered from the points by fitting their signal to T1 and T2, and not in the south; the change of S is printed too. C6 cross shear.

## 6. Part C, after WORDS.md is committed

SYSTEMATIC: P3 randoms subtracted, per bin with the redshifts of the bin. FAULT or REAL MASS: the choice that removes it (in the end nothing to subtract). NOT SETTLED: both, side by side, neither preferred. Both error forms (own patches with
the Hartlap factor; shape noise with the published correlation). Neighbours recounted for V8.

Hand estimate, unchanged from the criteria: part A agrees 85; FAULT 35, SYSTEMATIC 30, NOT SETTLED 30, REAL MASS 5.
