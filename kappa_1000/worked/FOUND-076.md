# FOUND-076, Connection-only gravity on the Maxwell algebra: FREE

The algebra does have a sound invariant form, but "homogeneous of degree one" leaves a free function of 64 variables, forbids no constant, and so ties a0 to nothing.

**Setting.** 16 generators: 6 turns J, 4 shifts P, 6 tensor charges Z, with [P,P] = Z, [J,Z] = Z, [Z,P] = [Z,Z] = 0. One connection holds everything: J part = spin connection, P part = the frame e/l, Z part = the field A. The action may depend only on M^AB = F^A ^ F^B, as f(M) with f(sM) = s f(M).

**The row's quickest kill fails.** The program finds every invariant bilinear form: three.
- two on JJ (the two usual ones of the Lorentz group);
- one with JZ and PP tied together; ZZ, JP and PZ vanish.

A general mixture has full rank 16. So a non-degenerate form exists although the algebra is not semisimple. The matching densities are total derivatives (Euler, Pontryagin, and a torsion term), so used one by one they give no equations of motion.

**1. The algebra holds no number.** Its derivations are 17: 16 inner ones and one more, P -> l P, Z -> l^2 Z. That one changes no bracket. It says that the unit of the frame and the unit of the uniform field are ours to choose. The semisimple relative ([P,P] = Z, [Z,P] = kP, [Z,Z] = kZ) loses this freedom, but only because the length 1/sqrt(k) was written in by hand.

**2. Degree one is a weak demand.** M has rank 6 at most, hence 81 free entries; the gauge group removes 16; 65 invariants stay. One carries the degree, the other 64 are pure ratios:

    f = M0 x (any function of 64 ratios).

For gravity alone (SU(2)) there are 2 such ratios, and general relativity is already one choice among many. For SU(2) x U(1), gravity with one push field, there are 6.

**3. It forbids no constant.** Take ordinary gravity, any constant V and any push energy with any a0. The metric enters without derivatives in the first-order form and can be removed. Let all curvatures grow by s. Then the metric grows by s, its volume by s^2, and the size of the push field measured in that metric does not change. So the action grows by s^2, which is degree one in M, for EVERY V and EVERY a0. Checked by program for five pairs (V, a0): the ratio is 1 to seven digits. Degree one is only the statement that the metric has been removed.

**4. The number in terms of f.** Write f along the push as rho_DE c^2 (-1 + c2 X^2 - c3 X^3 ...). The law's own push is (a0^2/(4 pi G)) (E^2/2 - E^3/3 + ...). The unit of X is set by the coupling to mass: at weak field the push has gravity's own strength, which fixes c2 X^2 = h^2/(8 pi G rho_DE). Then

    kappa = (8 pi c2)^(3/2) / (12 pi c3).

c2 and c3 are two independent slopes of the free function. Values tried run from 0.1 to 3.5; none is preferred.

**Two more gaps, not needed for the verdict.**
- The law's push has a term in |h|^3. A smooth expansion "to fourth order in the uniform field", as the row asks, has only even powers and would miss it. A function with roots in it can have it, but then it was put there.
- Z is a tensor charge (six fields) with a force on a charge, not an acceleration. The push is the gradient of one potential felt per unit mass by calm charge only. The ratio charge/mass is a further input.

**Second reading.** Use one natural formula for f, for instance (trace of the root of kM)^2, with k the invariant form. It is one choice among infinitely many, its mixture of the three forms is free (two ratios), and M has at least 10 zero eigenvalues, where the root is not smooth. Not pursued: any number from it would come from the choice.

**What carries the row:** the choice of the function f, and nothing in the premise makes it.
