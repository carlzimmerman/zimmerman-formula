# K20: (3, 2) is the only pair of whole numbers, of any size, that gives 1/2

**ONLY PAIR OF WHOLE NUMBERS.** 27 December 2026. Criteria: [FROZEN_CRITERIA_K20.md](FROZEN_CRITERIA_K20.md), committed alone first (fff5dd8ea0); the result was
known by hand beforehand, so nothing here is blind. Information only; adopts nothing; no gate word moves; frozen v3s kappa = 1/2 stays FITTED; footings never pooled.

## What is proved (Lean, `UniqueKappa.lean`, eight theorems with standard axioms only, no `sorry`)
Take the laws f(A) ~ exp(-lambda |A|^p) in d dimensions, a_T = c H_Lambda/(2 pi) as their mean and a0 as their root mean square.

- **The square of root mean square over mean is an infinite product** of s^2/(s^2 - 1) with s = d + 1, d + 1 + p, d + 1 + 2p, and so on. For (3, 2) it is
  Wallis's product, 3 pi/8.
- **Every factor falls when d or p grows, so kappa falls strictly with both**, for real numbers too.
- **So of all whole numbers d, p >= 1 only (3, 2) gives 1/2.** The flagship (to version 1.23) said this only for 1 to 6.
- With d = 3 no other real p gives 1/2, and with p = 2 no other real d.
- **The other side, proved as well:** among real numbers (3, 2) is one point of a whole curve: (2, 4.1125), (3, 2), (4, 1.4225). Being whole is what sets it apart.

The false twin (`UniqueKappa_MUTATE.lean`, the thermal period 4 pi for 2 pi) does not build. `kappa20_unique.py` checks the same by numbers: 5/5, exit 0; sabotaged 2/5, exit 1
(Q1, Q3 and Q4 fail).

## The nearest other pairs
(2, 4) 0.500476, **0.095 per cent** off; (6, 1) 0.497568; (2, 5) 0.497101; (5, 1) 0.504627; (2, 6) 0.495010. The flagship called (2, 4), (3, 1) and (4, 2) the near misses; (3, 1) is
6.4 per cent off and none.

## What it does not say
It does not derive 1/2. The law with p = 2 is the free quadratic energy of postulate TVP-1, the moments are the reading TVP-3, the scale is postulate TVP-T. A measurement that tells (3, 2) from (2, 4)
would need a0 to 0.05 per cent; the error today is 23 per cent.

## Where this goes
Version 1.24 of the flagship paper ([10.5281/zenodo.25688914](https://doi.org/10.5281/zenodo.25688914)). The short note TVP1 still says it for 1 to 6 only.
