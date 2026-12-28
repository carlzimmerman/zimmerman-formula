# LCC22 frozen criteria: an exact lone body with a working push, written out in Lean

2026-12-28, on Carl's request (2026-12-28). Committed with [LCC22_Statement.lean](LCC22_Statement.lean). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

**This page comes before the proofs.** When it was committed, no target below had been proved. The body had been found by hand and tested by numbers.

## 1. What was open

[LCC21](../../closure_2026_12_27/LCC21_an_exact_world_with_a_working_push/RESULT.md) wrote out an exact world in which the push acts, and proved that the whole action allows it. Its price was high: a box of endless flat layers, Lambda below zero, and a threshold that rises a million times more steeply than in proportion to the mean charge. For boxes with glued sides part of that price was proved to be needed. A lone body in endless space was left open.

**The question here:** is there one, with Lambda not below zero and the record's own kind of threshold rule? Write it out and prove that the whole action allows it, with the full equations of gravity and nothing dropped as small.

## 2. The body

A ball of calm matter at rest, alone in endless space. Gravity pulls it in, the push drives it out, and at every place of it but the centre the two cancel. Beyond its edge there is no matter. The push still acts somewhat farther. From there on the push is zero and the metric is exactly Schwarzschild's.

**How large it is,** by hand, with the record's eps = 0.003 and threshold 0.0741 (H0 = 67.4 km/s/Mpc; the two footings are never pooled):

| depth | area radius, canonical / alt | mass, canonical / alt | speed of a circling body at the edge |
|---|---|---|---|
| 0.000001 | 419 / 347 kpc | 8.8e12 / 7.3e12 Msun | 300 km/s |
| 0.035 | 14 / 12 Gpc | 1.0e22 / 8.3e21 Msun | 55,000 km/s |

The pull is 7.0e-12 m/s^2 (canonical) or 8.4e-12 (alt), nearly the same at every distance. A ball of the greatest depth would be larger than the part of the universe that we can see out to one Hubble radius, so for nature only very small depths have a meaning.

## 3. The price, said first

- **Lambda is zero,** put in by hand. In nature it is above zero. On the canonical footing a0 is itself tied to the density that Lambda stands for, and so is the constant in the record's threshold rule. Here a0 and the rule are kept while Lambda is set to zero.
- **No ordinary matter is in it.** So it says nothing on the law of galaxies. The push in the ball stays below the stretch of its rule that gives that law, though for deep balls only just (F2 is to prove it). The pull hardly changes with distance, so the speed of a circling body would grow outwards like the square root of the distance. It is not flat.
- **The matter lies denser toward the centre, like 1/r,** the pull does not fade there, and the curvature grows without bound. At the centre itself the equations hold in the integrated sense. By hand, some such thing is needed: near a smooth centre the flux is below the threshold, there is no push, and matter cannot rest.
- **The matter is fitted in.** How much rest mass and calm charge lies at each distance is chosen so that all stands still. Rest mass is never below charge, as the record asks of calm matter. By hand, the excess falls from about the share of the depth near the centre to about half of that at the edge. Balls of charged dust held in balance in this way have long been known in ordinary gravity (Majumdar, Papapetrou).
- **The number that the threshold reads is chosen.** In a box it is the mean charge. A lone ball in endless space has the mean charge zero, and the action does not ask that the two agree. Zero is allowed.

## 4. The targets, in words

| | statement |
|---|---|
| **W1** | **there is an exact lone body with a working push**, for all G and a0 above zero, every eps up to 1/2, every depth up to 1/10, and every threshold rule that has a continuous slope where it is read and a value there of at least eps + 2 depth; Lambda is zero. The whole action is stationary at all times and in all of space, under every smooth change of any one field within a bounded piece; the fields are continuous everywhere, with slopes that are continuous off the centre and bounded on every bounded piece; calm charge and rest mass lie at every place of the ball but the centre; the push acts there and somewhat beyond, and nowhere else; weight and push are above zero and cancel; outside the metric is Schwarzschild's |
| **W2** | the same with **the record's own kind of threshold rule and its numbers:** the square of the threshold is a constant plus a multiple of the mean charge, eps = 0.003, threshold 0.0741, any depth up to 0.035 |
| F1, to be false | with Lambda not below zero, no push acts in a round world at rest (W1 refutes it with Lambda zero; above zero stays open) |
| F2, to be false | somewhere in such a ball the push reaches the stretch of its rule that gives the law of galaxies |

## 5. How the body was found, and tested before the freeze

- For a round world at rest, the equations of gravity and of the push leave one function of the distance free. With one simple choice of it all others follow inside the ball by square roots, without any differential equation. The edge, the thin shell in which the push still acts, and Schwarzschild's field outside are then fitted on.
- By numbers: the whole action was written out again from its definitions, and its first change was worked out for random smooth changes of every field, at the centre, half way and at the edge, for three sets of numbers. It vanishes to one part in a hundred million or better, and each of nine spoiled worlds is seen.
- By numbers: every entry of `Lone` that can be computed was tested for 70 sets of numbers, edges of the allowed range among them. None failed.
- **An independent reader attacked the draft.** No target was found false or empty. One sentence was false: that the push stays *far* from the stretch that gives the law of galaxies. It stays only just below, and F2 now says exactly that. Mended besides: how far the push reaches beyond the ball was bounded by nothing, and is now; "nothing else" outside was wrong, since the flux goes on; the size, the bond between a0 and Lambda, the unbounded curvature at the centre, the uneven ratio of rest mass to charge, the speed that is not flat, and the mean charge zero were not told; and six smaller words said more than their formulas.

## 6. What counts

- **PROVED:** W1 and W2 as they stand, F1 and F2 refuted, no `sorry`, only Lean's three standard axioms, every file they rest on compiled again from source in an empty folder, accepted by Lean's own second checker.
- **PART PROVED,** with the names of those that are missing. If W1 is missing, the page says in its first line that no exact lone body with a push has been written out.
- **FAILED,** if W1 turns out false. That is then said in the first line.
- A statement found false or empty is said to be so; a corrected one stands beside it under a new name.
- Single changes of the frozen text and wrong proofs are tried at the end; each must be refused.
- An independent reader attacks proofs, words and page. What is found is printed, and mended with a date.

## 7. What no word here will say

- Not that such a body came about, or could; not that it is steady against small changes, nor "stable".
- Not that the law of galaxies holds in it, nor that a real galaxy's halo is such a ball.
- Not that the theory is right. The three failures on record stand (small satellites, the Milky Way, galaxies in clusters).
- Not that any of this is an advantage over ordinary gravity, nor that it is the first of its kind.

## Corrected after the commit

**28 December 2026, at the end of the lane.** The targets stand as committed; no word of [LCC22_Statement.lean](LCC22_Statement.lean) was changed.

- Section 2, the table: the speed of a circling body at the edge of the ball of depth 0.035 is 57,000 km/s, not 55,000. The number had been worked out from the least pull times the radius, without the growth of the rods. At the small depth the two agree. No target uses it.
