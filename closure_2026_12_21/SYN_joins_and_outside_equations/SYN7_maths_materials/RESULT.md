# SYN7 RESULT: no LEAD. 21 equations from mathematics and materials: 14 FAIL, 6 RENAME the law, 1 passed to SYN8

2026-12-21. Criteria `../FROZEN_CRITERIA.md` (99b687b7d8), candidates 89608f9d45, `DEPARTURES.md`. Information only; adopts nothing; moves no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Not reviewed. Literature is read from search summaries and abstracts: PROVISIONAL.

**In plain words.** We looked for an equation from another field that explains the galaxy law without having it built in. None does. Two come close on the weak limit, and both were largely on our record already.
Nothing here gives a switch between galaxies and groups, and nothing fixes kappa or 5.41. So nothing goes to SYN10.

Units a0 = 1: x total pull, y Newtonian pull, p = x - y extra pull, mu = y/x; the law is mu = x/(1+x).

## Closest: many thresholds side by side (candidate 4)

**Equation.** y = Int f(s) (x - s)+ ds. Each element passes nothing until the pull exceeds its own threshold s, then responds linearly. This is the threshold picture behind yield-stress flow, rough contact and hysteresis.

**What it gives.** y'' = f, so y = f(0) x^2 / 2 at weak pull, for any spread with a finite, non-zero share of elements near zero threshold. Five different spreads give the power 2 (`syn7.out`, B1). A spread that vanishes at zero gives 3, one that diverges gives 1.5.
Nothing cubic is put in by hand. a0 = 2/f(0).

**Why it is not a LEAD.**
- AG6B already has it, as clipping cells with a spread of capacities, including the fact that the full curve needs f = 2/(1+s)^3 exactly. The frozen words ask for something that survives the record check.
- It costs one equality: below threshold an element must cancel the pull exactly, not nearly (AG6B's "criticality"). One reading would explain it: if field energy is stored only in the difference between the pull and the acceleration of a medium,
  x - p, then adding the same constant to both changes nothing, and the coefficient must be one. That is a symmetry argument, not a mechanism: a medium at rest around a galaxy for billions of years is not accelerating, so the literal reading breaks. No earlier use of this
  reading was found by keyword search, which proves little.
- Its static equation is the bare law again, so it has the bare law's fails. The extra pull can never fall with x, so an isolated Sun leaves a full a0 at Saturn: 1.36e4 / 1.64e4 times the line NWT6 uses. Groups at R2500 stay short by +0.32 / +0.29 dex (FLP1). Growth is not quietened.
  Moving sources were not computed; without an equation of motion for the elements there is nothing to compute.

## Most instructive failure: let the same elements fill space instead of sitting on top of each other (candidate 5)

In a real three-dimensional composite the closed elements block each other. Effective-medium theory then gives a **finite pull below which nothing passes: 0.22 to 0.33 a0** for the five spreads (line 0.05). For the spread that gives our law exactly side by side, the composite
follows mu = (x - 1/3)/(x + 2/3): the same curve, moved up by a third of a0 (checked at five values, not proved). No galaxy could then have a total pull below a third of a0, and gas-rich dwarfs do.
- The literature agrees in kind: yield-stress flow through porous media has a threshold, with flow about (P - P0)^2 above it ([Liu et al.](https://arxiv.org/pdf/1811.09494)). The square is right; the threshold spoils it.
- The way out is a network held exactly at percolation at zero pull, which is what CFG773's bench composite assumes. That is again a tuned equality.
- **Lesson:** a mechanism for the weak limit has to act at every point at once (fields on top of each other). Grains, cracks and cells spread through space do not do it.

## Second instructive failure: holes in walls (candidate 7)

Take a linear medium cut by walls. A hole of radius a passes flux ~ a^(D-2) and costs volume a^D at pressure P. The best hole size gives an energy ~ g^D **in every dimension D**, so the cube in three dimensions; the wall spacing drops out; and a0 = sqrt(3 pi v) c sqrt(G rho) if the price is the
vacuum's energy (v = hole volume / a^3). That is the right limit and the right form of a0 from a linear law. It still fails:
- For an attractive force the hole sits at an energy **maximum**: too small it closes, too large it runs away. W4-23 found the same for a cell with one size, and this is that result in another dress.
- kappa is 2 pi for a round hole, and 1/2 needs v = 1/(12 pi). The number is a free shape.
- **Way out, attacked:** if the hole size had no motion of its own (a pure constraint) the maximum would do no harm. But then it is one more auxiliary field standing for the law, and nothing says why walls that stop gravity exist.

General form (K753; the step is certified again in `SYN7.lean`, 2 theorems, the twin fails): **a law linear at fixed state, whose state settles at its energy minimum, has an energy concave in x^2; the law's is convex.** With fixed disorder the limit of quadratic energies stays quadratic. So disorder or
cracks in a linear medium cannot give |grad phi|^3 unless elements have a threshold (candidate 4) or the state is not at a minimum (candidate 7).

## The four special questions

| question | answer |
|---|---|
| (a) linear law plus disorder or cracks gives the cube? | Only with thresholds, at one place, with one tuned equality. In space the threshold returns |
| (b) double-phase thresholds fix a number? | No. For exponents 2 and 3 in three dimensions q/p <= 1 + alpha/n asks alpha >= 3/2, and a Hoelder exponent is at most 1. The bounded case q <= p + alpha is met exactly at alpha = 1. Both concern a cubic term taking over at STRONG field; our law is quadratic there. Not used as evidence |
| (c) an exponent region that ends at a critical flux, as a switch? | Free boundaries between exponents exist ([p, q transmission problem](https://arxiv.org/abs/2106.07315)), but they sit at a value of the pull. Every mass has such a surface, and galaxies and groups share the same pulls (FLP1), so they are not sorted. In the weak limit a law speed can be built only from an outside speed, never from a0 and G |
| (d) solutions that saturate at a cap? | A cap on density is NWT7. A cap on the extra pull is CAP1. Neither gives a constant cold-to-baryon ratio |

## The table

Five questions: equation and source; dictionary; law or weak limit from a premise that lacks it; switch; number.

| # | equation, source | dictionary | law? | switch? | number? | word |
|---|---|---|---|---|---|---|
| 1 | Congested transport, min Int H(flux); its dual is a p-Laplacian ([Brasco, Carlier](https://www.ceremade.dauphine.fr/~carlier/bracar0912.pdf)) | flux = y, travel cost = x = H'(y) | no: H = (2/3) y^1.5 + y^2/4 + ... is the law transformed | no | no | RENAMES |
| 2 | Branched transport, cost flux^alpha, alpha < 1 (from memory) | flux = y | no: concave cost gives trees, ours is 3/2 | no | no | FAILS (wrong side of one) |
| 3 | Monge-Ampere ([gravity version](https://arxiv.org/abs/2405.15035)) | det of second derivatives = density | no: g ~ M^(1/3), no 1/r (own derivation, without the background term; the source says it is screened at short range and fails the solar system) | no | no | FAILS (wrong pull) |
| 4 | Threshold population, y'' = f | threshold s, share f | weak limit yes, full curve only with a chosen spread; on record (AG6B) | no | no, a0 = 2/f(0) | RENAMES (closest) |
| 5 | The same as a 3D composite ([bounds and estimates](https://repository.upenn.edu/meam_papers/282)) | secant effective medium | no: threshold 0.22 to 0.33 a0 | no | no | FAILS (finite threshold) |
| 6 | One yield stress; congestion cost with a linear part ([Brasco, Carlier, Santambrogio](https://www.ceremade.dauphine.fr/~carlier/bracarsanfinaljan2010.pdf)) | y = (x - 1)+ | no: constant extra pull | no | no | FAILS (weak limit) |
| 7 | Holes in walls (Neumann sieve, [Ansini and others](https://arxiv.org/pdf/math.AP/0605769)); price per volume added here | mu = 2a/L | weak limit yes, in every dimension | no | form of a0 yes, kappa no | FAILS (energy maximum) |
| 8 | Linear law with an adapting state | state sets mu | no, theorem | no | no | FAILS (wrong curvature, K753) |
| 9 | Linear law, fixed disorder, any contrast (standard; exact case not found in the search) | mu(place) | no: stays quadratic | no | no | FAILS (stays linear) |
| 10 | Double phase ([Colombo, Mingione](https://link.springer.com/doi/10.1007/s00205-015-0859-9)) | a(place) mixes 2 and 3 | no: both powers put in | place function put in | no, see (b) | FAILS (inputs) |
| 11 | Variable exponent, electrorheological fluid ([two power-law materials](https://arxiv.org/pdf/0907.0731)) | p = 3 or 2 by place | no | put in | no | FAILS (inputs) |
| 12 | Forchheimer; pre-Darcy clay flow ([review](https://curie.pnnl.gov/sites/default/files/sandiadocs/M4FT-13LB0807052-Fluid-flows-in-low-permeability-media-Non-Newtonian-flow-in-clays.pdf)) | gradient = x, flow = y | Forchheimer: linear then square, reversed. Pre-Darcy with an exponential threshold term is AG6B's exponential cells | no | no | RENAMES |
| 13 | Glen flow, shear thinning, creep (from memory) | stress = x, rate = y | no: the power is an input (2 is needed, ice has 3) | no | no | RENAMES |
| 14 | Total variation, Perona-Malik (from memory) | edge-stopping = mu | no: mu falls with x | no | no | FAILS (wrong sign) |
| 15 | n-Laplacian: conformal; space is p-parabolic exactly when p >= n ([Euclidean case](https://arxiv.org/pdf/0909.0430v1.pdf)) | p = 3 is the smallest power for which a lone mass has no finite potential at infinity | no: needs "take the smallest", a premise nobody supplies; otherwise Milgrom's stretching symmetry | no | no | RENAMES |
| 16 | 3-Liouville, finite mass ([Esposito](https://arxiv.org/pdf/1609.03608)) | gas of spread sigma in the weak limit | no, law assumed | a critical mass, G M a0 = (81/4) sigma^4 exactly (81 pi checked); sigma is an input | no | passed to SYN8 |
| 17 | Bernoulli free boundary, two phases | boundary at a value of x | no | no: every mass has one | no | FAILS (does not sort) |
| 18 | Obstacle problem, crowd motion, plastic torsion (from memory) | cap on density or pull | no | no: NWT7, CAP1 | no | FAILS |
| 19 | Space-charge current J ~ V^2; turbulent drag (from memory) | current = y, voltage per layer = x | square yes, from a linear carrier law plus Gauss | no | layer thickness is an input | FAILS (needs a steady current, dissipates) |
| 20 | Choked compressible flow (from memory) | flux = y | no | needs dy/dx = 0; here dy/dx = x(x+2)/(1+x)^2 > 0 | no | FAILS (never chokes) |
| 21 | Tug-of-war games (from memory) | mixing odds set p | no: p is an input | no | no | RENAMES |

## Limits

- "Side by side" and "effective medium" are static. Effective-medium theory is unreliable near its threshold, but a threshold there is what the flow literature also reports. The size 0.22 to 0.33 could move.
- "On record" and "not on record" rest on keyword searches.
- Rows marked "from memory" were not looked up. None of them sets a hopeful word.
- The mutation run exits 1 on A1, A2, B1, B2; A3 and B3 have no script mutation (DEPARTURES 5).

SYN; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
