# A local action for the switch that weighs a whole surface: by hand, and lines, written before its programs (27 December 2026)

**Question.** The [switch whose push does not bunch matter](../smooth/README.md) weighs all matter inside a closed surface at once. Is there an action, made of fields and their slopes at one place, whose switch does this? Or can it be shown that there is none?

## By hand

**1. The mass is a flux, and a flux is local.** All matter inside a closed surface = flux of the pull of all matter through it, over 4 pi G. The same holds for any other sum over the inside: solve one more potential with that density as its source, and take its flux.

**2. The hard part is the number one.** A field can be told to be constant along a surface (its slope points across). Then it can read the *mean* of any local density on that surface. But a mass is not a mean, it is a sum. To read a sum one needs a local density whose own sum over one closed surface is a fixed number, whatever its shape.

**3. There is one: how much the surface's normal turns.** Its density is the Gauss curvature, made of the first and second slopes of the potential. Over one closed surface it adds up to 4 pi (1 - holes), however bent. As far as I know it is the only density of this kind made of a surface's shape alone; I have not proved that here. So

> **1/M = (turning / 4 pi) / (flux / 4 pi G),** exact for every closed surface without a hole.

It is 1/M that is read, so nothing blows up: matter is never negative, the flux never zero. **A surface with one hole reads 0, with more holes less than 0: it counts as heavy, law off.** That is not the old rule. Checked on small lumps ([turning_by_hand.out](turning_by_hand.out)): 1.00 for every single piece without a hole, two pieces 2, eight lumps in a ring 0. (Two pieces are two surfaces; each reads its own.)

**4. The action.** In the clock's own slices, with only slopes along the slice:

- U, the potential of all matter: D^2 U = 4 pi G (all matter at rest).
- W, the same potential, smoothed over a length l and with a reach Lr: (1 - l^2 D^2)(D^2 - 1/Lr^2) W = 4 pi G (all matter at rest). **Its level surfaces are the surfaces that are weighed.** n = its normal, B = the turning, B^i = 1/2 eps^ijk n.(D_j n x D_k n).
- v = 1/M, constant on each surface: Dv x DW = 0.
- Balance on each surface: v (DU.DW) - G (B.DW) + D.(q) = 0, with a helper q that runs only along the surface, q.DW = 0. Summed over a closed surface q drops out, and what is left is the box above.
- Mean pull on the matter inside, ordinary and cold apart: fluxes of two more helper potentials, made numbers in the same way.
- Each of these equations is put into the action with a multiplier. Then the clock's price h(1/v) e1 is added, as before.

**Every term is a product of fields and slopes at one place.** The multipliers' own equations carry the push back to matter: it is then exactly the slope of the price with matter, nothing left out, and momentum balances because nothing in the action names a place. None of the new fields has a time derivative, so none of them is a new wave. **The price for that: they answer at once within a slice, as Newton's potential does.** That needs the clock's preferred slices, which this theory has anyway.

**5. Why the smoothing l.** Real galaxies are made of stars. Two stars about 4,000 times the Earth's distance from the Sun apart can open a tiny hole in the surface of their galaxy, and one hole anywhere turns the whole surface off. By hand about 0.2 such holes per surface at 10 kpc in a galaxy like ours, few but not none, and groups of stars will add more. Any l from about a parsec up removes them. It also gives the neck a floor: the push there stays finite.

**6. Why the reach Lr.** The old rule weighs *in free fall*: each surface sees the potential less the mean pull on what is inside. Such surfaces cannot be the level surfaces of one field: those of the cluster cut through those of the galaxy. So the clause has **no exact copy of this kind.** But a potential with a finite reach feels a far cluster's even pull much less, and has one single set of surfaces. In a round lump nothing changes: the surfaces stay round and the flux is that of the true pull. **By hand:** for 1e11 Msun at 1.5 Mpc in a cluster and Lr = 200 kpc the surface ends near 110 kpc, in free fall near 85 to 100, with the whole pull near 70.

**Two lengths by hand: main l = 5 kpc, Lr = 200 kpc.**

## What is not asked again

In a round lump the reading is the mass inside r, digit for digit the old one. So the lone galaxies, their light, groups, clusters and ellipticals of the [last page](../smooth/README.md) stand as they are, with their FRAGILE word.

## Lines (canonical and alt, never pooled)

| | number | word |
|---|---|---|
| **I, does it weigh** | 1/v from slopes on the surface alone, against all matter added up inside: every wave of N, program one | PASS if never off by more than 2 per cent, STRAINED to 5, FAIL above |
| **N, bunching** | as in LINE_SMOOTH, surfaces of W; now with waves up to 5 e-folds in radius as well | PASS to 0.3, STRAINED to 1, FAIL above |
| **Z1, Z2, Z3, P** | as in LINE_SMOOTH, surfaces of W, law and price less the mean pull inside; two programs | as there |
| **Q, holes** | lone galaxies of 1e11 and 10^11.5 Msun with 2 to 16 companions of 1/100 to 1/10 of their mass, and loose groups of 3 to 12 galaxies whose whole mass is under the step: share of the volume that should be lit and lies on a surface with a hole | PASS to 2 per cent on average, STRAINED to 10, FAIL above |

- **YES, AT A PRICE:** I and Q PASS, nothing fails in either program.
- **YES, STRAINED:** nothing fails in both programs, but the line above is not met.
- **NO:** something fails in both programs.
- **FRAGILE** if a row changes the word: Lr = 100 and 400 kpc, l = 1 and 10 kpc, clusters of 1e14 and 10^14.5 (all for Z and P).
- **Beside, no vote:** no reach at all (Lr without end).
- **Known answers:** N and P with l and Lr switched off against the last page.

## Not blind

I know the last page's numbers. N with long waves gave 0.66 there without these surfaces, so STRAINED is what I expect here. The by-hand checks above were run before these lines.

**Expected:** I PASS 0.9. N STRAINED 0.8, PASS 0.1. Z's no failure 0.85. P PASS 0.5, STRAINED 0.45. Q PASS 0.75. YES, AT A PRICE 0.6; STRAINED 0.25; NO 0.15.

**What a yes would not be:** a finished theory. No one has shown that the whole action behaves in motion, and the clock's memory (settled, kick, mark) is taken over as it was.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## Addendum, written AFTER the runs (27 December 2026, late evening). No line above is changed

1. **The distances by hand in point 6 are wrong.** For 1e11 Msun at 1.5 Mpc the programs give, toward the cluster: Lr = 200 kpc **78 and 66 kpc** (program one, two), not 110. Whole pull, no reach **14 and 12**, not 70. Free fall (last page) 78 and 68. The choice Lr = 200 was made on the wrong numbers. It was not changed afterwards.
2. **No closed surface.** Close to the cluster's middle a small galaxy can have no closed surface of W at all. The lines did not say what then holds. Both programs: nothing lit, law off, no push.
3. **The step inside.** Far out (1.5 to 2 Mpc) the surface of a galaxy of 10^11.5 Msun (canonical) can itself hold more than the step allows. Such places are left out: 12 in all, 8 in the row Lr = 100 kpc and 4 in the row of clusters of 1e14 Msun. None in the main row.
4. **The known answer for P cannot be had as written.** Without l and Lr the surfaces are those of the whole pull, the last page's were those of free fall. The two are not the same thing, so there is nothing to compare. What is left is the round known answer of `surfaces.py`, and the two programs against each other.
5. This addendum and the mended programs should have been committed before the graded runs. They were not: they are committed together with the result.
