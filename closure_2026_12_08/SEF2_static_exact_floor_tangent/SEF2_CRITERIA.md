# SEF2 frozen criteria: a static-exact floor with the phantom's secant and tangent kept apart

Written 2026-12-08, before any SEF2 script or number. Committed alone. Opened on Carl's words "Yes, freeze it", in reply
to SEF1's closing offer of a lane that redoes stage A with the two coefficients kept apart, to settle whether any exact
floor exists.

Information only: adopts nothing and changes no gate word (G8 stays as recorded). kappa = 1/2, 5.41 and ell FITTED.
Footings never pooled. No particle is used. No new fetch; JPK1's fetched formulas may be used.

**Not blind.** Read before writing:
- SEF1's RESULT (origin 9bb638e1b6). Its frozen static model gave the chi equation's residual E the secant m in its
  value and in its variation, and so found a tuned branch with an "exact" law. That word is withdrawn. Its post hoc,
  with tangent w != m, has the simplest member bending the law by (kappa/2)(m - w) F^2 / (1 + m F^2).
- The memory lesson [secant vs tangent]: values on the background take the secant, first variations take the tangent,
  and a control must set tangent = secant.
- A by-hand identity, computed before this file: on SFA1's law (nu^2 - nu = 1/y), the radial tangent
  w_t = d(y nu)/dy - 1 equals m^2 / (2m + 1) with m = nu - 1. It agrees to 1e-12 at y = 1e-4, 1e-2, 1 and 100.

## 1. Question

Inside SEF1's family, is there a member that puts an unfiltered floor under the clock's kinetic symbol (K) without
a ghost (H), and keeps SFA1's static law exact up to a constant G rescale (S2) once the phantom's response is the
true linearisation?

## 2. The response (frozen)

The phantom's linear response is a tensor: m delta_ij + (w_t - m) g^ g^. Transverse to the background field it is
the secant m; along the field it is the tangent w_t. In frozen-Fourier with one k at angle theta to the field, the
response coefficient is

    theta_c = m + c (w_t - m),   c = cos^2 theta in [0, 1].

## 3. The family and the static model (frozen)

SEF1's family, unchanged: q(P, chi, E) with six coefficients, each c0 + c1 F^2, times delta k^2, with P = Phi - xi-dot.

Static equations, k = 1, units 4 pi G = 1:
- the base equations as in SFR1: Phi equation -2 chi + 2 rho; chi equation -2(Phi - chi) + 2 m F^2 chi, where the
  background uses the secant;
- the q term's contribution, by the chain rule, with:
  - E's value: Phi - (1 + m F^2) chi (secant);
  - dE/dPhi = 1;
  - dE/dchi = -(1 + theta_c F^2) (tangent).

**(S2)** holds if Phi / (phi_N (1 + m F^2)) = s0, a constant, identically in F^2, m and c, with w_t = m^2 / (2m + 1)
(the law's curve). An information line also records whether it holds identically in independent (m, w_t).

**(K)** and **(H)** are as in SEF1: lim_{F -> 0} K_kin / k^2 > 0, and K_kin > 0 for every F in (0, 1] at both
footings' w, using the dynamic E with the band's w.

Powers n >= 1 are not redone. The case c = 0 is exactly SEF1's static model, and SEF1 found no floor there for n >= 1.
Any (S2) member must also pass c = 0, so none exists for n >= 1. The script prints this inference; it does not
recompute it.

## 4. Stage A (sympy)

- Build the static system for the general member and solve.
- Set the polynomial identity (numerator - s0 (1 + m F^2) denominator, with the 2m + 1 factor cleared) to zero
  coefficient by coefficient in (F^2, m, c).
- Solve for the 12 coefficients and s0.
- For every branch, compute K_kin, its F -> 0 limit, and its sign on F in (0, 1].
- The word comes from the branches. If the solver returns a parametric branch, the script exhibits a concrete member
  passing (S2), (K) and (H), or proves that the floor vanishes identically on that branch.

**Controls.** A failed control makes the word NOT EVALUABLE.
- **KT1:** with theta_c replaced by m (c-independent secant), the static solution of SEF1's tuned branch is exact
  (it reproduces SEF1's stage A).
- **KT2:** SEF1's simplest member q = 2u chi (P + E) at c = 1 reproduces `sef1_posthoc.py`'s ratio with w_t in place
  of w.
- **KT3:** the E^2 member is exact for every c. This is the positive control for (S2): its variation vanishes on
  E = 0.
- **KT4:** the P^2 member reproduces JPK1's A3 for every c. It has no E, so the tangent cannot enter.
- **KT5:** w_t = m^2 / (2m + 1) against d(y nu)/dy - 1, numerically at y in {1e-4, 1e-2, 1, 100}, to 1e-9 relative.

## 5. Stage B/C, only if a member passes

JPK1's rows run on that member, as in SEF1's D1, with its own K_kin. If K_kin reduces to K0 + (1 + K0) w F^2, the
kappa grid is used.

## 6. Words

| word | condition |
|---|---|
| **A STATIC-EXACT FLOOR EXISTS** | some member passes (S2), (K) and (H). Beside it, the JPK1 rows' word on that member, per footing |
| **NO STATIC-EXACT FLOOR IN THIS FAMILY** | no member passes (S2), (K) and (H) |
| **NOT EVALUABLE** | a control fails, or the solver cannot settle a branch |

**Pre-registered information, not graded:** the smallest bend on SEF1's tuned branch. That is the largest non-constant
part over y in [1e-4, 1e2], c in [0, 1] and F^2 in [0, 1], at kappa = 1e-9 and 1e-5, minimised over the branch's free
parameters on a stated grid. JPK1's P^2 member is printed beside it.

## 7. MUTATE and Lean

- **MUTATE:** require (S2) only at c = 0 (SEF1's model). The search must then find SEF1's tuned branch and read
  A STATIC-EXACT FLOOR EXISTS. If the main word is NONE, this shows that the c-dependence is what closes it. Own
  output files.
- **Lean:** `SEF2.lean` re-derives the word from the count of members passing (S2), (K) and (H), and each footing's
  stage B/C word if stage B runs. It must exit 0. `SEF2_MUTATE.lean` claims the other word and must exit 1.

## 8. By hand, before any number

- At c = 0, (S2) is SEF1's condition. The tuned branch survives: K0 + (1 + K0) w F^2, with
  u_CE = (u_PC u_PE + u_PP) / (u_PE + 2 u_PP) and so on, and v = 0.
- At c = 1 the q term's chi-variation picks up (w_t - m) F^2 (2 u_PE Phi + 2 u_CE chi + 2 u_EE E) from dE/dchi.
  E is not zero on the modified background, so this does not vanish. For it to cancel for every m, the bracket must
  vanish on the solution. That ties u_PE and u_CE to the floor-carrying u_PC, and the tie is what SEF1's branch used
  to cancel the bend. The filtered v parts can absorb F^2-dependence but not the m-dependence of w_t - m.
- **Guess: NO STATIC-EXACT FLOOR IN THIS FAMILY.** Only E^2 (no floor) and members with no unfiltered a-coupling
  survive. JPK1's and SEF1's bends would then be the floor's unavoidable price, and the information line gives the
  smallest bend (about kappa/4 by hand, from SEF1's post hoc).
- **Risk:** a branch where the E bracket vanishes identically through u_EE tied to u_PE and u_CE with an m-independent
  combination. Stage A tests that.

## 9. What SEF2 does not do

- No nonlinear action. Frozen-Fourier per direction, not the full spherical background.
- No new fields, and no DR4 refit.
- If the word is NONE, any choice between accepting a bounded bend (SEF1's member, about kappa/4) and opening a
  new-field lane is Carl's. Neither is adopted here.
