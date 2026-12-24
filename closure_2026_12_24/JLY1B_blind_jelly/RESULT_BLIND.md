# JLY1B: the blind second program for JLY1's question 1

2026-12-24. Written from JLY1's criteria page, MWF1's page and result, and MWF1B's programs only (from these: data, ordinary matter, fit and words). The solver is its own. **Not fully blind:** a one-line index of the project's notes was in view from the start and calls JLY1 "HALF A REPAIR so far", which by the page's rules means question 1 came out STRAINED or better. No number of the first program was seen, and nothing here was changed after the first fit. Footings canonical / alt, never pooled.

## What was done

Order by order in Legendre polynomials, the energy of the moved charge, its gravity and its push is made stationary with quadratic finite elements in ln r (`jelly.py`). The radial displacement has no derivative in the energy and is removed point by point. Three unknowns are left: the sideways displacement, gravity's potential and the push's potential. Even orders 2 to 60, 520 shells from 0.01 to 1000 kpc. The fit solves this field anew at every step, with no table for the cold part.

## Words

| alpha | canonical | alt |
|---|---|---|
| **1 (votes)** | **STRAINED**, 47.0; worst: speed at 20 kpc, 2.87 low | **ONE MILKY WAY DOES IT**, 42.2; worst: speed at 20 kpc, 1.86 low |
| 0.3 | STRAINED, 50.8; 2.99 low | ONE MILKY WAY DOES IT, 45.4; 1.99 low |
| 3 | STRAINED, 45.6; 2.78 low | ONE MILKY WAY DOES IT, 41.4; 1.76 low |
| no movement | STRAINED, 44.9; 2.66 low | ONE MILKY WAY DOES IT, 41.5; 1.62 low |
| 0.0001 | FAILS, 71.0; 3.37 low | FAILS, 69.4; star column 3.49 low |

Chi-square is for 46 degrees of freedom; "worst" is the largest miss among speeds and priors, in errors. At alpha 0.3 both words sit on their line (3 and 2 errors).

**Best fits at alpha 1**

| | canonical | alt |
|---|---|---|
| speeds + pulls + priors, p | 8.3 + 36.0 + 2.7, 0.43 | 3.8 + 36.4 + 1.9, 0.63 |
| speed at the Sun, 20, 50 kpc | 235.0, 200.1, 185.2 | 235.0, 204.0, 190.6 |
| off, in errors | +0.3, -2.9, +0.2 | +0.3, -1.9, +0.6 |
| pull at the Sun (66.4 +- 2.2, no vote) | 70.3 | 70.5 |
| disc length, column, bulge (1e10), gas | 1.96, 31.0, 1.58, 0.97 | 2.01, 31.4, 1.40, 0.95 |
| largest single miss among the 43 pulls | 2.19 | 2.25 |

**MWF1's own rows at alpha 1: both words are FRAGILE.**

| row | canonical | alt |
|---|---|---|
| disc length 2.64 +- 0.13 | STRAINED, 62.1 | **STRAINED**, 54.8 (disc length 2.56 off) |
| column +- 2.1 | STRAINED, 47.3 | ONE, 42.4 |
| bulge 1.56 +- 0.3 | STRAINED, 46.3 | ONE, 42.0 |
| bulge 0.70 +- 0.1 | **FAILS**, 50.6 (speed at 20 kpc 3.28 low) | **STRAINED**, 43.8 (2.24 low) |
| 5 per cent on each pull, quadrature / straight sum | STRAINED, 41.4 / 29.3 | ONE, 36.2 / 23.9 |
| Monari's speed 230.8 +- 3.2 | **FAILS**, 48.3 (3.04 low) | **STRAINED**, 43.4 (2.05 low) |
| eps 0 | STRAINED, 47.4 | ONE, 42.4 |
| beside: 5 per cent shared by all pulls | STRAINED, 45.5 | ONE, 41.7 |

Ordinary matter alone: 344.9, FAILS, as in MWF1B.

## The largest squeeze (best alpha 1 fits, 4 to 20 kpc)

| | canonical | alt |
|---|---|---|
| largest abs(e_11 - e_22) | **0.557** | **0.534** |
| where | 4.0 kpc, in the plane | 4.0 kpc, in the plane |
| at the Sun's radius, in the plane | 0.243 | 0.234 |
| falls below 0.5 at | 4.5 kpc | 4.3 kpc |

It sits on the inner edge of the range and goes on rising inward (0.79 / 0.77 at 2 kpc). Sign: squeezed north to south. The largest e_n1 is 0.031 / 0.030, the largest S (section 1's own measure) 0.39 / 0.38. **If "strain at most 0.5" means e_11 - e_22, it is missed between 4 and 4.5 kpc; if it means S, it is met.** The page does not say which. First order is stretched there either way.

## Checks

- **Alpha 0.0001 against MWF1B's exact fluid:** speeds within 0.6 per cent. Pulls 1.1 to 4.9 units too high, up to 4.4 canonical and 4.9 alt at the prior centres (so alt is over the page's 4 units there), 3.1 / 3.5 on a short, light disc. The cause is first order, not the program: with only 5 per cent of the not-round matter switched on, the exact fluid and this solver agree to 0.17 units (not-round part, scaled up) and 0.6 per cent in the not-round part of speed squared at the Sun and 20 kpc (2 per cent at 50 kpc, where that part is small). **Passed on speed, over the line on pull for alt.**
- **No movement:** 44.9 / 41.5, the numbers MWF1's result prints for its stiff limit. Alpha 1e6 gives the same field. Passed. Against the round reading (43.9 / 41.5) it turns 1.3 to 2.9 km/s slower at the Sun and 20 kpc; see choice 1.
- **Finer grid:** twice the shells and orders: 0.000 km/s, 0.001 units at alpha 1; 0.02 km/s, 0.6 units at alpha 0.0001 (a hair over the aim of 0.5; its row only). Ordinary matter solved afresh on a halved grid at the best fits: 0.01 km/s, 0.07 units, chi-square unchanged. Passed.
- **Force balance** in the (r, theta) plane, strains by differences from the displacement: residual 5e-6 radially, 6e-5 sideways. Passed.

## Choices

1. The round state follows from the ordinary mass inside r, as section 2 says. MWF1B's round reading uses the disc's own pull in the plane instead; that is a different model and is not used here.
2. The push may turn freely as long as its divergence is minus the charge density. Only this gives the calm fluid back at small alpha.
3. Which strain question 5 means (above).
4. "5 per cent added to each pull's error": given both ways, no word depends on it.

Not done: questions 2 to 5, and any solution beyond first order. With a squeeze of 0.24 at the Sun and more inside, the size of the second order is not known from here; at small alpha it is worth up to 5 units of pull.

Files: jelly.py (solver), checks.py, run.py (fit), checks.out, run.out.

JLY1B; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.
