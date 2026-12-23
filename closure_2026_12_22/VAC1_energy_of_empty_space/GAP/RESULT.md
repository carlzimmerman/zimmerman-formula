**Canonical: NO SELECTION. Alt: NO SELECTION.**

# GAP: a galaxy inside de Sitter space does not pick a value of kappa

2026-12-22. Information only; adopts nothing; no gate word moves; kappa = 1/2 stays FITTED. Not independently reviewed. Premises came first (`PREMISES.md`).

## In plain words

KDL1 left one place open where a0 and Lambda could be tied together: the full nonlinear field of a galaxy in a space with dark energy. For static round galaxies that place is now searched, with the full metric out to and through the cosmological horizon. **For every kappa and every mass below the largest that fits, a solution exists.** No value is singled out.

## What was found, by choice of clock

**(a) Clock at rest with the galaxy everywhere.** A horizon always forms, with a finite temperature that varies smoothly with kappa, and the first law holds in the limit of a small mass. But the slope of the metric at the horizon grows without end, as a0^2 ln(1/distance), for every a0 > 0. Strictly regular means a0 = 0. The effect is tiny. A clock cannot be held at a black hole's horizon at all.

**(b) Clock flowing everywhere.** Exactly Schwarzschild-de Sitter. Regular, no law, no a0 (BHS1).

**(c) At rest inside, flowing outside.** Works for every kappa:
- Let go at the balance radius r_0, where pull and repulsion cancel, the outside is exactly Schwarzschild-de Sitter with M = Lambda r_0^3/3. The clock's speed squared there is Lambda (r - r_0)^2 (r + 2 r_0)/(3r), never negative. a0 is absent, so horizon, temperature and first law are the usual ones.
- It can let go no earlier than the peak of the law's extra mass, r_pk = 0.74 to 0.96 r_0 in the cases run. Beyond the peak the extra density is negative and the clock's own mode grows (HLT1). Both demands together fix r_j = r_pk. That removes the free constant of BHS1 A2, but gives a radius, not kappa. This join needs mu_K = 0 outside too; the join at r_0 does not.

**Why nothing can break.** Eliminating one unknown, the coefficient that would have to vanish is -2 r a0 sqrt(F) (2x + x^2)/(1+x)^2, with x = pull/a0. It is never zero while F > 0. No fold, no threshold.

**Why no weak-field condition can ever select kappa.** Multiplying a0 by t is the same as multiplying the mass by t^3, with lengths t times larger and Lambda fixed. So whatever holds for galaxies of all masses at one kappa holds at every kappa.

**Existence argument with the full metric (paper).** Choose any small smooth lapse slope that vanishes at r_0. One equation gives F (Lean: exactly one root). The matter density read off tends to Lambda/(4 pi G) > 0 as the slope goes to zero, so it stays positive for small slopes, for every a0. The programs use larger slopes.

## Limits

Orbits below light speed need about G M a0 < c^4. For a cluster of 1e15 Msun that is kappa below about 3e8 on either footing. With the largest mass it would be about 15, but only for a compact body, so it is no bound. The window (LCK3: 0.456 canonical, 0.377 alt) is far inside. No lower limit.

## Checks

- `gap_derive.py`: equations from the four-dimensional action by machine. All pass.
- `gap_solve.py`: kappa 0.01 to 100, both footings. Given bodies up to 1e-3 of the largest mass: 64 of 64. Heavier, up to 0.99 of it, by construction: 112 of 112. A second method agrees on r_0 to 3e-4. (With a mass of 0.1 and kappa = 100 the first test ball is too compact; a larger body works.)
- `gap_horizon.py`: two integrators, the original equations, the first law. `gap_join.py`: choice (c).
- Each has a control that exits 1.
- `GAP.lean`: 12 main theorems, 5 altered copies proved false, standard axioms, no sorry. **Lean does not prove the field equations, nor that the density is positive.** It proves the weak-field galaxy for every a0, and the pieces of the full-metric one.

## Walls

No number is produced, so walls 1 to 4, 6 and 7 do not apply. Wall 5: no time scale tested. Wall 8, below.

## Independent prediction

With join (c) at r_pk, a lone galaxy of 6e10 Msun has a flat curve only to about 0.32 Mpc; then the pull falls as 1/r^2. Weak lensing sees no clear decline to about 1 Mpc (abstract, https://arxiv.org/abs/2406.09685). **That strains this choice of clock, not a value of kappa.** Neighbours and cosmic matter are left out.

## Not covered

Changing or not round fields; mu_K > 0 where the clock is held (then the law does not hold); the space stiffness where the law acts; KDL1's gaps 2 to 4 beyond this. Stability is taken from HLT1's weak field.

## What would change the word

A new term that contains a0 and Lambda together, or a rule outside the action for where the clock lets go that also contains a0.

**Numbers tried: 2,** both limits (15 and 3e8); no value of kappa was proposed.
**Nearest rows:** K111 (weak field, no threshold), K266 (local horizon crossing, another action), K024, K091; KDL1 C1, C3. New here: the full metric from centre to horizon in the adopted action, the slide, the fixed join.

---

## Corrections after review, 2026-12-22

The text above stays as handed in. Where the two differ, this section rules. Review: `../REVIEW_C/REVIEW.md`. Verdict: UPHELD WITH CORRECTIONS.

1. **"In the adopted action"** needs the addition: *with mu_K set to zero where the clock is held*. That switch is by hand; with one constant mu_K everywhere the clock at rest is not solved.
2. **"For every kappa and every mass a solution exists"** is shown for some body. For given bodies it is numerical: 64 cases here and 82 by the reviewer with an equation of state, all but the most compact ones work. Lean's `no_selection` contains no density and no second equation.
3. **The place where the clock lets go is free**, anywhere from r_pk to r_0. "Fix r_j" and "removes the free constant" are withdrawn: the rule that picks r_pk rests on a clock mode the record calls HEALTHY. That the clock is held at all is an assumption.
4. "Nothing can break" is too strong: one coefficient cannot vanish while F > 0.
5. **The scaling argument is wider than claimed:** it also holds for fields that change in time and are not round, if slow and weak, without the stiffness terms, for a rule meant for all masses. The clock's constant and the stiffness length could only trade kappa for themselves.
6. Relativity breaks it by a0 R/c^2: at most 6.5e-5 for the largest clusters, 1e-23 for a neutron star. Only something as large as the horizon could select.
