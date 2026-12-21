# NO-SELECTION

The premises give kappa^2 = 8 pi / Delta. They do not give kappa. For every kappa > 0 there is exactly one place X where
the law can end (S16), and for every kappa there is a J that satisfies all the premises (S17). kappa = 1/2 is the
same statement as X = 54.278. That trades one free number for another. kappa = 1/2 stays FITTED.

Information only. Adopts nothing. No dark-matter particle.

Files: `SHO1.lean` (51 theorems, `compile.txt`: exit 0, axioms propext, Classical.choice, Quot.sound only),
`SHO1_MUTATE.lean` (30 wrong twins, all 30 fail, `compile_MUTATE.txt`: exit 1), `sho1.py` (all checks pass),
`sho1_MUTATE.out` (8 pi G changed to 4 pi G: seven checks fail, exit 1).

## Premises

- **[A] Action.** S = (c^4 / 16 pi G) Int sqrt(-g) [R - 2 J(Y)] dt d^3x + matter, Y = |A|^2/c^4, A the acceleration of
  the preferred frame, J(Y) = Lambda - 2 a^2 [u - ln(1+u)], u = sqrt(Y)/a, a = a0/c^2.
- **[E] Einstein reading of a constant.** A constant J0 in this slot is a vacuum density: J0 c^2 = 8 pi G rho.
- **[K] Definition of kappa.** a0 = kappa c sqrt(G rho).
- **[P1] New postulate, not in the adopted action.** J = 0 where gravity is Newtonian.
- **[P2]** J at zero field is the dark energy. Lambda is not a separate constant.

Write m(x) for the interpolating function, x = g/a0, and Delta(X) = 2 Int_0^X x (1 - m) dx.

## The derivation

**Step 1. Action to static Lagrangian.** Not in Lean; sympy A1 to A5. Take g00 = -(1 + 2 Phi/c^2),
gij = (1 - 2 Psi/c^2) delta_ij. The second-order part of sqrt(-g) R gives Psi = Phi. Also Y = |grad Phi|^2/c^4. What is left is

    L = -(1/8 pi G) [ |grad Phi|^2 + c^4 J(|grad Phi|^2/c^4) ] - rho_m Phi .

**Step 2. Static field equation.** S1 `first_variation`: the variation of L along q is
-(1/4 pi G)(1 + J_Y) <grad Phi, q>. Integrating by parts (not in Lean; sympy A4) gives

    div[ (1 + J_Y) grad Phi ] = 4 pi G rho_m ,   so   mu = 1 + J_Y .

**Step 3. The adopted mu.** S4 `Jlaw_deriv_u`: dJ/du = -2 a^2 u (1 - mu). S5 `Jlaw_deriv_Y`: J_Y = -(1 - mu) with
mu = u/(1+u). S5b `adopted_flux`: for the adopted J, the variation is -(1/4 pi G) mu(|grad Phi|/a0) <grad Phi, q>.
S6 `static_law`: mu(g/a0) g = gN is the same as g^2 = gN (g + a0).

**Step 4. The constant of J is invisible here.** S2 `zero_mode`: J and J + C have the same first variation.
S3 `no_rule_from_field_equation`: no rule that reads only J_Y can return J(0). So P1 is a real extra premise.

**Step 5. From the field equation to the energy difference.** S7 `vacuum_difference`, for any m:

    J(0) - J(end) = 2 a^2 Int_0^X x (1 - m) dx = a^2 Delta(X) .

S8 `Delta_cut`: if the law ends sharply at X (m = 1 beyond), nothing more is added beyond X.
S9 `Delta_pos`: if m < 1 below the end, then Delta > 0, so the zero-field state lies above the Newtonian one. With P1 the
dark energy comes out positive.

**Step 6. kappa.** P1 gives J(0) = a^2 Delta. P2 and [E] give a^2 Delta c^2 = 8 pi G rho. [K] gives a^2 c^2 = kappa^2 G rho. So

    kappa^2 = 8 pi / Delta .

`kappa_bookkeeping` (the algebra), S10 `kappa_from_action` (law ending at X), S11 `kappa_from_action_tail` (no end, Delta
finite). S12 `kappa_half_iff`: kappa = 1/2 if and only if Delta = 32 pi.

**Step 7. The adopted function must end.** S13 `Delta_mu`: Delta(X) = 2 [X - ln(1+X)]. S14 `Delta_mu_unbounded`: this goes
to infinity. S15 `uncut_has_no_vacuum`: with no end, no constant makes J finite at the Newtonian side, so P1 cannot hold.

**Step 8. The trade.** `f_strictMono`: X - ln(1+X) is strictly increasing. S16 `every_kappa_one_end`: for every
kappa > 0 there is exactly one X > 0. S17 `premises_select_nothing`: for every kappa > 0 there is a J that satisfies
every premise of S10 with the adopted mu. **The premises alone select nothing.**

| kappa | 0.1 | 0.3 | 0.5 | 1 | 3 | 10 |
|---|---|---|---|---|---|---|
| X (in a0) | 1264 | 144.6 | 54.28 | 15.36 | 2.71 | 0.588 |

**Step 9. Numbers.** S18 `end_at_half`: kappa = 1/2 gives 54.27 < X < 54.29 (numerically 54.27785).
S19 `end_window`: kappa from 0.47 to 0.71 gives 28 < X < 62 (numerically 28.31 to 61.01).

**Step 10. Shapes that need no end.** These two have a fixed Delta, and both miss the window 0.47 to 0.71.

| shape | Delta | kappa | theorems |
|---|---|---|---|
| m = 1 - e^-x | 2 | kappa^2 = 4 pi, 3.545 | S20 `Delta_exp`, S21 `Delta_exp_limit`, S22 `kappa_exp` |
| RAR kernel | 4 pi^4/15 | kappa^2 = 30/pi^3, 0.984 | S23 `muRAR_spec`, S24 `rar_moment`, S25 `rar_by_parts`, S26 `Delta_RAR`, S27 `kappa_RAR` |

The RAR kernel was the stretch goal. It is certified in full: the kernel is defined by inverting
x = s^2/(1 - e^-s), s = sqrt(gN/a0), and the integral is done as 24 zeta(4).

## What is assumed

[A], [E], [K], P1, P2. Lean certifies that the conclusions follow from them. It does not certify them. P1 is the weak one:
the adopted action does not contain it, and step 4 shows the static equation cannot supply it.

## What Lean does not certify

| step | how it was checked |
|---|---|
| weak-field limit of the covariant action, Psi = Phi, Y = \|grad Phi\|^2/c^4 | sympy A1 to A3, A5 |
| integration by parts to the divergence form | sympy A4, at three points of one test potential |
| sign and factor of the vacuum term | sympy A6, A7: varying the lapse in R - 2 J0 gives H^2 = J0/3 |
| the P.A - W(K\|P\|) form equals the J form | sympy A8, at one set of numbers |
| the preferred-frame equation holds for the static frame | symmetry argument only: under t -> -t a term linear in the frame's perturbation changes sign, so it vanishes |
| the cosmological constant dropped inside an isolated system | assumed, as usual |
| whether a sharp end is healthy (mu jumps from X/(1+X) to 1, 1.8 % at X = 54.28) | not checked here; lane SHO2 |

## Corrections and warnings

1. **A sign in the lane brief.** It paired J' with 1 - mu. The correct relation is J_Y = -(1 - mu). The final
   formulas in the brief and in the frozen criteria are right.
2. **A trap for the adopted function.** dJ/du = -2 a^2 u(1 - mu). For mu = u/(1+u) alone, u(1 - mu) equals mu, so
   dJ/du looks like "-2 a^2 mu". That is an accident of this one function. The general statement uses J_Y.
3. **The one-page action in the 2026-11-07 theory file carries the law twice if read literally**: once in J(Y) and once in
   P.A - W(K|P|). With the screening term off, that would give mu = 1 + 2 J_Y = (u - 1)/(u + 1), which is negative
   below a0. This is a known erratum (QX17): the law appears once. This derivation uses it once, in the J form.
   In the P form the sector's value at zero field is 0, so P1 and P2 there mean adding a constant by hand.
