# GRH3B plan: a blind second program for GRH3's parts 1, 2 (clusters) and 3

2026-12-26. Written before any run. Information only; adopts nothing; moves no gate word. Tests the page [GRH3](../GRH3_a_slow_touch_settles/FROZEN_CRITERIA.md). Not opened: any other file of GRH1, GRH2, GRH3, GWP14B, or their run files; no git log.

**Base.** GWP14's own programs (one push shared by all calm charge), text read only and changed in a copy: `grh3b_lib.py` lays the lines below on it, each replaced line found exactly once.

**What is put in.**
1. A second state for each calm charge, settled or not. All start loose.
2. Field nodes for settled charge beside those for calm charge. The wall's depth W(r) is the integral outward of a0 b dS/dD at D_k. Settled charge feels the slope of (push depth - W), by the same weights as the push, so the force is the slope of one energy.
3. D_k = G M_settled / (a0 r^2), as written, without taking off the cosmic mean. The push keeps GWP14's treatment of the mean. D0 in S is the D0 of the moment (it rises with the expansion in GWP14).
4. A slow touch of two calm charges: every loose one that the touch changes becomes settled; W goes into warmth, and half of the change of W within the step too (as GWP14 does for the push).
5. A fast touch: a calm charge breaks only if its own speed is above a sixth of (G M_total(<r)/r)^(1/2), M_total with ordinary matter. Depth: push minus wall for a settled one. If that is below zero it is paid from the pair's relative motion, charge by charge; what cannot pay does not break. Positive depth is warmth, as in GWP14.
6. The step is also held by the wall's own stiffness.
7. In the share of the push, sums over every step of the last 5 Gyr, weighted by the length of the step.

**Choices where the page is silent.** Charge that still spreads with the universe may touch and so settle: that is GWP14's program and the page's "no other condition". A row beside, no vote, forbids it (GWP14's blind twin did). A second row beside takes the mean off D_k. A galaxy of 6.6e10 Msun gets the half-size 8 (M / 1e11)^0.3 = 7.06 kpc (the rule of the sizes used for the other masses).

**Runs.** 7,200 shells of the galaxy's own region, all the same charge, and 720 outside; seed 1; histories 0 to 11; both footings. Clusters: X-COP and CLASH at 0.4, 0.25, 0.6, GWP1's grade.

**Known answers,** all before the runs that vote: (a) to (d) as given, and the lone ball with breakings too.
