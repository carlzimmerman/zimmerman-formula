**CONDITIONAL**, on premise 1: *the extra pull is what is left of the total pull after many equal layers.* No medium found supplies it.

**What changed since SHO22.**
- Premise 2 (the quadratic loss) can be replaced by a symmetry: the loss energy does not change when all lengths are stretched, in three dimensions. With premise 1 and many
  layers this forces x/(1+x), with one free scale (proved). The symmetry is the weak-field law in another form, so it adds no new fact about a medium.
- Premise 1 cannot come from the simplest kind of action. A stack of two or more equal layers, each touching only its neighbours, with the gravitational field touching the
  first, has no joint energy that returns the last output as the extra pull (proved). An end term allows it, but then every layer must already contain the law of the whole
  stack (proved).

Information only. Adopts nothing. kappa = 1/2 stays FITTED. Not blind. Not reviewed. 3 kappa trials, none in the window.
Units a0 = 1: x total pull, p extra pull, y = x - p Newtonian pull. Adopted law p = x/(1+x).

## 1. Premise 2 is the weak-field law

If the extra pull is what is left, the lost part is x - p = y, the Newtonian pull. So "the loss is quadratic" and "y = x^2 at weak field" (flat rotation curves) are
one statement. Three things then need a reason: (a) what is left is the extra pull; (b) the power 2; (c) the response is repeated many times.

For (b), let the loss energy be F(|grad phi|), unchanged under phi(X) -> phi(sX) in D dimensions. Then F(sx) = s^D F(x), so F = F(1) x^D and the loss is x^(D-1).
It is quadratic exactly for D = 3 [`scale_free_loss_quadratic_iff`]. The energy |grad phi|^3 is not smooth at zero, and that is what gets round SHO22's objection that a smooth vector
law has no x^2 term. **Known:** the scale symmetry of the weak-field limit and its cubic energy are Milgrom's (from memory, not looked up here).
The ordinary field energy x^2 does not have this symmetry; only the loss is assumed to.

**Main theorem** [`symmetric_layers_force_law`]. Premises: n equal layers; one layer takes away F'(x), up to a rest of third order; F scale-free in three dimensions; the output is
the extra pull. Then for n -> infinity p = A x/(A + x), A = 1/(3 F(1)). The square, the level and the bend are outputs. A is free.

## 2. The media

| id | medium | supplies | assumes | killed or limited by |
|---|---|---|---|---|
| M1 | pairs that destroy each other for a fixed time | premise 2, if the pull is a density (a density is never negative, so n^2 is natural) | premise 1 as a starting condition; one common age | no reason for the start or the age; with renewal at random the law changes (section 4) |
| M2 | flux lines that cancel in pairs | nothing | - | **killed**: lines of opposite sign cancel, the net flux stays the same [`net_flux_conserved`] |
| M3 | loss with the stretching symmetry | premise 2 | premise 1, many layers | see section 3. **Best** |
| M4 | relaxation along the clock's time | as M1 | premise 1 as a start; no action, it dissipates | **killed as stated**: a0 = c/age is 6.7 times too large |
| M5 | relaxation along the radius | premise 2 only | a centre or a starting radius | a0 goes as 1/(path length), so it differs from place to place; a preferred centre breaks momentum conservation (argued, not computed) |
| M6 | finite number of carriers, filled by the total pull | level | equal rates | restates the answer (SHO14 C2). Same function as M1 at unit time, different equation: M6 is a steady state, M1 has none |
| M7 | carriers made by the Newtonian pull, destroyed by the total pull | the whole law with one scale, weak-field law included [`balance_forces_law`]; no layers, no depth | that the making sees y only and the destroying sees x | **restatement**: the premise p x = A y is already x = A p/(A - p) (SHO14 C6c). Also needs fast rates (section 3) |
| M8 | flow down the cubic energy \|P\|^3/3 | premise 2 from M3's symmetry; the Riccati equation | start at P = g; unit length of flow | one finite step is a true action, but gives p + p^2 = x; many steps are nested minima, not one action |
| M9 | stack with one joint energy | - | - | **no-go**, section 3 |
| M10 | Gaussian mode with stiffness 1 + x | the logarithm in U = x - ln(1+x) | the term x, removed by hand | SHO28 S4 again |

**Common answers.**
- *Curl and momentum.* The total field stays a gradient. M1, M3, M6 and M8 give p as a function of the total field at the same point, so the finished static law has an energy and conserves momentum.
  M7 is a function of the Newtonian field instead. The two kinds agree on a sphere and differ for a disc. That difference is known from the two standard forms of modified gravity and was not computed here.
- *Health.* All laws in section 4 have 0 < p' < 1, so 0 < A < 2 along the field (SHO18). One step taken at the input, p = x - x^2, falls and is unhealthy. This is the health of the finished
  law; none of the media has a covariant action of its own.
- *The lost part.* The lost flux is the Newtonian flux and ends on the visible mass. In M1, M4 and M7 energy also leaves the carriers. No equation here says where it goes or how it gravitates.

## 3. Why premise 1 resists

**Joint energy.** E = Sum e(p_(k-1), p_k) + t(p_n), p_0 = g, stationary at p_k = q(p_(k-1)), with extra pull -dE/dg = p_n.
1. The field touches only the first layer, so the slope of e in its input at (a, q(a)) is -q^n(a).
2. An inner layer balances its neighbour, so the slope of e in its output is q^n(q(a)) > 0.
3. The last layer has no neighbour, so that slope must be 0. Contradiction for every n >= 2 [`no_stack_without_end_term`].
4. With an end term, e(a, q(a)) = U(q(a)) - U(a) + constant, U' = q^n [`layer_energy_is_the_answer`]. Such stacks exist [`stack_with_end_term_exists`] but contain the answer.
5. One layer is fine: it is the adopted form P.A - W [`one_layer_exists`].

In words: reaction acts on the first layer, while the premise needs it to act with the strength of the last. The theorem covers equal layers, neighbour coupling and a field that touches the first
layer only. It does not cover unequal layers, a field that touches every layer, extra fields that enforce a one-way chain, or a medium that dissipates.

**Depth.** a0 = 1/(depth), so depth must be the same everywhere.

| reading | result |
|---|---|
| T1: time = age, 13.8 Gyr | a0 = 6.9e-10 m/s^2, 6.7 times too large; kappa 3.68 canonical, 3.04 alt. MISS |
| the same at redshift 1 | a0 2.36 times larger, flat speed at fixed mass 24 per cent higher. Not compared with data here |
| T2: time = 1/sqrt(4 pi G rho) | kappa 3.54 canonical, 2.93 alt. MISS |
| T3: M7, A = ratio of two rates | free. The same in every galaxy, since it is a ratio and not an age |
| M7 with rates made of c only | c/a0 = 92 Gyr. Starting empty, after 13.8 Gyr the extra pull is 14 per cent of its settled value at x = 1 and 1.5 per cent at x = 0.1. **Killed**; to be within 5 per cent at x = 0.03 after 1 Gyr the rate must be about 5700 times larger |

## 4. Prediction and check

The layer medium has equal depth for all carriers and a very large number of steps. Leaving either gives a **larger** extra pull:
- *Spread in depth.* For any spread with the same mean, p > x/(1+x) at every field [`spread_raises_pull`; Jensen's inequality].
- *N steps.* The cubic term is 1 + 1/N in place of 1.

| law | p at g_N = 10 a0 | x^3 term | SPARC: D/error at mass-to-light 0.4, 0.5, 0.6 | word |
|---|---|---|---|---|
| **layers (adopted)** | **0.92** | 1 | 0 | - |
| carriers renewed at random | 2.17 | 2 | +0.2, +2.4, +4.0 | DISFAVOURED |
| spread, k = 2 / 4 | 1.44 / 1.15 | 1.5 / 1.25 | -0.5, +1.6, +3.2 / -0.9, +1.1, +2.6 | NOT SEPARATED |
| one step, p + p^2 = x | 3.16 | 2 | +0.9, +3.2, +4.8 | DISFAVOURED |
| 2 steps | 2.00 | 1.5 | 0.0, +2.3, +4.0 | DISFAVOURED |
| 4 / 16 steps | 1.44 / 1.05 | 1.25 / 1.06 | -0.6, +1.8, +3.5 / -1.1, +1.3, +3.0 | NOT SEPARATED |

D is the loss in -2lnL against the adopted law, with a0 and error floor refitted (149 galaxies, SHO7's likelihood; rule fixed beforehand). Nothing is REFUSED: at mass-to-light 0.4 no law is separated.
This is SHO7's degeneracy again. The data lean towards many steps and equal depth, and the lean depends on the stellar masses. It does not confirm layers: the adopted law fits the same whatever its origin.

## 5. Dark energy

No candidate ties the lost energy or the medium's density to the dark energy: the loss is zero where the field is zero (SHO22 `no_loss_at_zero_field`), and the scale A is free.

## 6. Rounds

2: M1a, M1b (ages), M7a (death by meeting only: p^2 = y(1 - p/A), level free, SHO14 C11), M7b (rates from c), M9a (no end term).
3: M3a (in two dimensions, or with a smooth loss, the power is 1 or 3, and rotation curves are not flat), M3b (main theorem), M9b (end term).
4: M8a (finite steps), M4a (redshift 1). 5: M3c (one step only: p + p^2 = x, or a law that falls).

## 7. What is left

A reason for premise 1. The open doors are the cases the no-go leaves out: a field that touches every layer, one-way chains held by extra fields, or an open medium that dissipates.
In each, the healthy covariant action and the gravity of the lost energy would have to be shown.

## 8. Certificate and limits

`SHO35.lean`: exit 0, 9 theorems of this lane plus `thin_layers_unit`, copied from SHO22; axioms propext, Classical.choice, Quot.sound only. `SHO35_MUTATE.lean`: 9 wrong copies, each fails on
its own, exit 1. Lean certifies that conclusions follow from premises, not the premises.
Not in Lean: everything numerical, M5, M10, the settling times, the fits, the 1 + 1/N term.
`sho35.py`: all checks pass, exit 0, a few seconds. MUTATE (loss as the cube, M7's carriers die at rate p^2): 6 checks fail, exit 1. It reads SHO7's core and the SPARC files and changes neither.
Credit: thin layers and limits of repeated maps (SHO22's sources), pair kinetics, Langmuir, Riccati and Jensen are standard. No search for prior use in a galaxy law was made in this lane.
