# GEOM-089, Growing quantity on the levels of the deep law: DEAD

The quantity does grow, but it grows for every vacuum energy, and a0 is not in it at all.

**The idea.** For a family of potentials there is a mass-like quantity that only grows as one goes outward from level surface to level surface; that is a known way to prove that mass is positive. The weak-pull end of the galaxy law is the very last member of this family. Asking for growth round every mass, with dark energy present, was meant to leave one ratio of a0^2 to the vacuum energy.

**The chain.**
1. In the weak-pull law the potential round a mass M is Phi = sqrt(G M a0) v, where v has unit flux: the integral of |grad v|^2 over any level surface is 4 pi.
2. The growing quantity at this end of the family is F = e^v (4 pi + Int |grad v|^2 dA - Int H |grad v| dA), with H the mean curvature of the surface. In flat empty space the bracket is 4 pi + 4 pi - 8 pi = 0, as it must be with no mass.
3. Round one mass with vacuum energy, f = 1 - 2m/r - Lambda r^2/3, this gives F = 8 pi e^v (1 - sqrt f), and its growth is

       dF/dv = 4 pi e^v [ (1 - sqrt f)^2 + Lambda r^2 ].

**Where it fails** ([program](GEOM-089.py), [output](GEOM-089.out)).
- The right side is a sum of two terms that are never negative. So F grows for every mass and for every vacuum energy from zero up. Nothing is chosen.
- a0 has dropped out. The weak-pull equation does not notice if the potential is multiplied by a number, so only v, the part without a0, can enter. If the true potential is put in instead, with beta = sqrt(G M a0)/c^2, the bracket in flat empty space is 4 pi (1 - beta)^2: no longer zero with no mass, so it is no measure of mass any more.

This was worked by hand for round bodies only. That is enough to end it: a condition that holds for every value cannot pick one.

**What carried the row:** that the size of the potential matters to a quantity made from its level surfaces. It does not.
