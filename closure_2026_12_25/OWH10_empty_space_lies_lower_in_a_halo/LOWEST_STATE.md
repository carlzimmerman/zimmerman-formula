# OWH10, a note: is the round halo the lowest state of its energy?

2026-12-25. Sums on paper, no vote, no run of the lane touched. **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 are FITTED; B is set by hand. Footings never pooled. Cold dark energy, never a particle.

**Why it was asked.** OWH10 lets empty space lie lower by B wherever a halo's own calm pull is above a set strength g. So a halo gains by holding more volume above g. If a disc, a ring, a thread or a few lumps held more than a ball, halos would leave their round shape, or run away without a lowest energy. The [page](FROZEN_CRITERIA.md) only said that they cannot. Here it is worked out.

**Answer: a lowest energy exists (proved). No small change of shape gains (proved to second order). No large one was found that does (searched, not proved).**

N is the calm mass; V0 = (4 pi/3)(G N/g)^(3/2) is the volume of any round halo that lies inside its edge.

1. **Two halos far apart hold less than one.** a^(3/2) + b^(3/2) < (a+b)^(3/2). Two equal ones hold 0.71 of V0.
2. **There is a floor: never more than 4 V0.** Take the depth psi of the charge's own pull, and any depth s. Through a surface of equal depth goes at most the flux 4 pi G N, so where the pull is above g the places less deep than s fill at most 4 pi G N s/g^2. The places deeper than s fill at most (4 pi/3)(G N/s)^3, because of all bodies of one volume the ball has the least capacity. At s = (G N g)^(1/2) the two add up to 4 V0. The same two facts, taken level by level, give 2.22 V0.
3. **Every small change of shape loses.** A ripple in the pull outside, e Y_l, of order l changes V0 by

       -(3/8) (l+1)(l-1)(2l+1) e^2 <Y_l^2>

   to second order: nothing at l = 1, which is a shift of the whole halo, and a loss at every l from 2 on. Integration over the angle gives the formula back for l = 1 to 8 (within 0.2 per cent).
4. **Large changes, by numbers** ([output](owh10_lowest.out)): even discs, discs with charge going as 1/R, rings and threads of any size, and 24 searches with 2 to 7 lumps. All end at V0 or below. The search first showed up to 1.09 V0. That was the climb learning its own sample places by heart: measured again with 1.5 million fresh places, no end is above V0 by more than its error (the highest, 1.003 +- 0.012).

The step of the energy is not sharp but lies between g/2 and g. That changes nothing: such an energy is a sum of sharp ones, each with its own g.

**Lean** ([file](OWH10_Lowest.lean), [check](lowest_lean.out)): point 1, the sum of the terms in point 3 with its sign for every l, and the last step of point 2 (from the two bounds to 4 V0) are proved, on Lean's three standard axioms. Three false versions are refused. Not in Lean: the two bounds themselves (flux and capacity, both textbook) and the expansion behind point 3.

**What it does not do**
- That a ball holds the most of all shapes is a conjecture here. Proved is only the factor 4 (2.22).
- This is the new energy alone. The push's own energy, the pull and the motion come on top.
- It does not hold the calm charge up over a galaxy's disc. Charge that lies flat deep inside hardly changes the pull at the edge: a tenth of the charge, flat within 0.15 of the edge, costs about 2e-7 of the new energy. So the Milky Way's failure stands.
- It says nothing on why B has its value, and it is no evidence over ordinary halos, which merge without any rule.
