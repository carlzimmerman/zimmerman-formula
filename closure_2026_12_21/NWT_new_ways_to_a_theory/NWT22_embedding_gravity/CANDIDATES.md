# NWT22 CANDIDATES: spacetime as a surface in a flat space (Regge-Teitelboim). Committed alone, before any script or number of this lane

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings (canonical a0 9.3603e-11, alt 1.1312e-10
m/s^2) never pooled. Criteria: `../FROZEN_CRITERIA_NWT22_25.md`, row NWT22, with sections 2 and 3 of `../FROZEN_CRITERIA_NWT8_17.md`.

## 1. Record check: not ALREADY DONE

A search of tracked .md, .py, .tex, .lean and .txt files for Regge-Teitelboim, embedding gravity, embedding matter and isometric embedding finds
no lane that varies the surface. Nearest: `real_research/GEOMETRIC_FRAMEWORKS_FIVE_TESTS_2026-06-09.md:46` (a flat embedding used to read off
accelerations, Einstein's theory unchanged) and STRNO3 / K1 (brane worlds with a gravitating bulk: other theories).

## 2. The theory

g_mn = d_m y . d_n y in a flat bulk of N <= 10 dimensions; S = Einstein-Hilbert + matter, varied in y. Then, with b_mn the second fundamental
form (normal vectors), G = K (T + tau), K = 8 pi G/c^4, and
  D_m tau^mn = 0,   tau^mn b_mn = 0.     (RT)
tau is the embedding matter. Gauss: R_mnrs = b_mr.b_ns - b_ms.b_nr. No free function and no new constant in the action.

- **E1**: the surface has the symmetry of the flat expanding universe (five dimensions).
- **E2** (the rescue of E1 at test 1): one bulk time, ten dimensions, the surface crumpled on a length l, b_ij spanning all six normal directions
  ("free"); the metric is smooth, the embedding is not symmetric. The published slow-motion limit (arXiv 2009.06950) is of this kind.
- **E3** (the rescue of E2 at test 2): the same with more than one bulk time, so that normals can have negative length.

## 3. Tests in order; stop at the first real fail after a rescue

1. **Expansion.** tau's energy against a in radiation and matter eras; dust means a^-3, w = 0, from before recombination. What fixes the amount.
2. **Motion.** Sound speed and own forces. Lines read from DCS1 R2: forest sound speed <= 13 km/s, no stiffness needed for dust. A squared speed
   that is negative with growth rate proportional to wave number, without limit, is a FAIL (no lawful evolution from given starts), not a softness.
   Method: principal symbol of the second variation about any solution,
   P^AB = Q(b^A, b^B) + K tau^mn k_m k_n delta^AB, Q(h) = k^2 h.h - 2|k.h|^2 + 2 h h_kk - k^2 h^2; frequencies are the roots of det P = 0.
3. **Static galaxy**: the law or its deep limit; cold part out of the disc; an acceleration scale. 4. Stability (shares test 2's symbol). 5. Planets, lensing.

If the lane stops at test 2, tests 3 to 5 are given as remarks, not graded.

## 4. Controls, breaker, expectation

- Controls: Q vanishes on pure coordinate changes; tau -> 0 returns gravitational waves at c; Gauss and (RT) hold to rounding for every sampled
  background; E1's roots from the general code equal the hand formula; the slow-motion growth rate derived a second way from the published equations.
- MUTATE: the sign of tau in P is flipped (embedding matter of negative energy). The analytic word for E2 must change; the run must exit 1.
- Lean: exact dust needs R_mn u^m u^n <= 0 when normals have positive length; sign and floor of the pressure; no stable root of the slow pair for
  positive density; the bound on the share for E3. The twin must fail.
- **Not blind.** The dispersion relation and the pressure sign were worked by hand while this file was written, and point to a FAIL at test 2 for E2.
  The frozen expectation (cold part 0.4, both 0.03) was written before that.
- What would break the FAIL: a sampled free background of positive density whose twelve roots are all real; or an E3 surface that is stable with a
  cold share of 5.41/6.41.
- The words cover smooth surfaces in a flat bulk with this action only.
