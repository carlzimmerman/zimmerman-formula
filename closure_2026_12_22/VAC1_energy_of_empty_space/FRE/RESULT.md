# FRE: the full equations by themselves say nothing about kappa: **NO SELECTION on canonical, NO SELECTION on alt**

2026-12-22. Information only; adopts nothing; kappa = 1/2, 5.41 and L* stay FITTED; footings never pooled. Rules: `../ADDENDUM_A3.md` (edf52b133d, committed alone first). The argument is not new for one case: BHS1 has it for a black hole. Its general form and the proof are new here, as far as the record was searched.

## Result

The covariant equations (E1) to (E4) of the adopted action (QX17, with the stiffness of QX17D) are written in Lean as partial differential equations for an **arbitrary metric**: no symmetry, no weak field, no slow motion.

1. **`free_fall`.** Let the clock run at rate 1 everywhere, with P = 0 and lambda = 0. Then the theory's equations hold **exactly when** Einstein's equations with Lambda hold for the same metric and matter.
2. **`every_kappa_full`.** So one metric, one matter content and one clock solve the theory for every a0, every mu_K and every stiffness length at once. Radiation, lumps, waves, collapse and the expansion are all in this one world, because the matter is arbitrary.
3. **`no_consequence_full`.** Whatever the full equations say about a0 alone, for such a metric, is true for every a0 > 0.
4. **`pull_off`.** Wherever P = 0, a0 is in none of the four equations, whatever the clock does. This includes the cold part carried by the clock, spread evenly.
5. **`synchronous`.** In coordinates with g^00 = -1 and g^0i = 0 the time coordinate is such a clock. That such coordinates exist around every point is textbook and not proved here.
6. Not empty: `flat_example`. Altered copies proved false: `altered_offset` (an energy left in the law at zero pull: then one metric cannot serve two values of a0) and `altered_rate` (a clock at another rate).

**What makes it work** is one property of the law: at zero pull it has no energy and no push (W(0) = 0, W'(0) = 0). `altered_offset` shows that this is the property that matters. A law that kept an energy s a0^2/K at zero pull **would** tie a0 to the vacuum; that s would be a new number put in by hand.

## Check by numbers (`fre.py`, control `FRE_MUTATE=1`)

An exact expanding universe with Lambda and a lump as large as the horizon (Lemaitre, Tolman, Bondi), all tensors computed from the metric. Three places, 2GM/(R c^2) = 0.19 to 1.14. Kappa 0.01, 0.5 and 5, both footings, mu_K = 0 and 30 H0/c: every equation is met to 4e-31, and the misfit does not move with kappa. Control, a clock pushed with 0.24 to 118 a0 and the law on: the misfit is 1.5 in units of H0^2/c^2 and moves with kappa by 1.5; exit 1.

**Lean:** `FRE.lean`, exit 0, standard axioms only, no sorry (`compile.txt`).

## What this does not show

- **On such a clock the law is silent.** This world has no galaxies that follow the law. Those need a clock held at rest, which the action does not do by itself (BHS1, FPC1). For them see IND and GAP, with their own limits.
- Clocks in free fall can cross later; the statement holds where they do not.
- A **lumpy** cold part carried by the clock pushes the clock, so P is not exactly 0. Estimated push for a contrast of 1: at most 2e-8 a0 for 1/mu_K = 5050 pc and lumps of 1 Mpc or more. For 1/mu_K = 10 Mpc it is 0.06 a0 on 1 Mpc and 2e-5 a0 at horizon size.
- Lean certifies that this follows from the equations as written, not that they are the right ones, nor that they were copied correctly.
- It is what one expects of a classical action: a coupling in it is free. Here that is shown, not assumed.
