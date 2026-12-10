# ZBS2 frozen criteria: is the law's phantom the clock's conserved charge in MUT2's carrier, and if not, the dust profile

2026-12-09, committed alone before any ZBS2 script or number. Opened on Carl's "swing" after ZBS1 (origin c0f38e61a4:
G0b-R INTERIOR DEPENDS ON THE DUST PROFILE / same, exterior NOT EVALUABLE, with the load-bearing caveat that the
construction C-flow needs the phantom NOT to be the conserved charge). kappa = 1/2 and 5.41 FITTED. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m s^-2, never pooled. Cold dark energy is a gravitating field component, never a
particle. **Information only. Adopts nothing. Changes no gate word. G0b stays FAILS / FAILS until Carl's dated
decision.** No fetch, no new simulation: sympy and stored numbers only.

**Not blind.** Read before freezing: ZBS1 (step 0, criteria, RESULT, zbs1.py), G0B_DERIVE2 REPORT S2,
FLH1 RESULT section 2 (L2, L3, L4), JCL1 statement rows H1/H3, MUT2 REPORT section 3, ASG1 RESULT carrier row Q,
GMA1 criteria section 2 (C5's written action and its stated "Pi = dL/d(xi-dot), on the background the screened phantom
density"). The derivation below is redone from the action, not copied from GMA1's statement.

## 1. The carrier (MUT2's, unchanged)

MUT2's action = the record's khronon-QUMOND carrier (ASG1 row Q, written as C5 in TWA1 / GMA1) + the body-keyed screen S
on W_Q + a chameleon chi_c with its own potential and a (beta/M_Pl) chi_c T matter coupling. Non-relativistic weak-field
reduction (GMA1 section 2), khronon tau = t + xi, psi = Phi - xi-dot (the clock's lapse combination), law field chi:

    L = (1/2K) [ -|grad Phi|^2 + |grad(psi - chi)|^2 + S W_Q(|grad chi|) + mu_K^2 psi^2 ] - rho_b Phi
        - (1/2) Pi |grad xi|^2 (Clebsch tilt term)  + chameleon sector (no xi, no Phi-xi mixing beyond matter T)

W_Q(g) = a0^2 Q(g^2/a0^2) - g^2, Q'(z) = nu(sqrt z). The chameleon and the screen are carried as stated in MUT2.

## 2. Q1: the derivation (sympy, `zbs2_q1.py`)

1. The khronon's shift symmetry xi -> xi + c gives the Noether charge density N = dL/d(xi-dot) and the conservation law
   d_t N + div(N grad xi) = 0 (the xi equation). Derived by sympy from the Euler-Lagrange operator in 1+1 (enough: every
   term is a divergence or a total derivative of the same form in 3D; a 3D check of the one identity used is printed).
2. The Poisson source: the Phi equation written as Lap Phi = K (rho_b + X); X is computed by sympy.
3. The law equation (chi) gives the law part of X in terms of grad chi.

Words, per footing (a0 enters only W_Q, so the derivation is footing-blind; each footing is still graded and printed
separately):
- **Q1 PHANTOM IS THE CHARGE**: X == N identically (as sympy expressions, with the chi equation used only to name the
  law part), and the chi equation makes the law part of N equal to the law's phantom density rho_ph = div[(nu-1) grad chi]/K
  (S-screened). Then C-flow's premise fails and G0b-R falls back onto the 1-7 % supply wall (ZBS1 K0); Q2 is not run.
- **Q1 PHANTOM IS NOT THE CHARGE**: X - N contains the phantom (the law part of the Poisson source is outside N).
- **Q1 NOT EVALUABLE**: a control below fails.

## 3. Q2 (run only if Q1 = IS NOT)

The radial profile of the swept dust inside R_3 from the record's own flow solutions (FLD1 shells, CSD1 flow), replacing
ZBS1's readings (a)/(b) in ZBS1's R1 harness unchanged (175 SPARC galaxies, Upsilon 0.5/0.7, q_flow from R6CONV S-seed,
headroom h 0.0344 / 0.0352 dex). Words per footing: **Q2 INTERIOR PASSES** (rms <= h), **Q2 INTERIOR FAILS** (rms > h),
**Q2 NOT EVALUABLE** (no stored profile, a control fails, or Q1 = IS THE CHARGE, in which case the construction does not
exist).

## 4. Controls

- **K0**: reproduce ZBS1's S-seed numbers from the stored inputs (R1(a) rms 0.0488 / 0.0454, R1(b) 0.0124 / 0.0114,
  D_3 range 0.0095-0.0681 / 0.0086-0.0616) to 1e-4.
- **KJ (JCL1 / FLH1 identity in form B's v3s form)**: the same sympy routine, applied to FLH1's 1D reduction of v3s
  (L = (mu^2/2K) Y^2 + P Y_x - W(P) - Phi_x^2/(2K) - rho_b Phi, Y = theta_t + theta_x^2/2 + Phi), must find X == N
  ("is the charge"), reproducing FLH1 L2 (N_tot = rho + (-P_x)). If it does not, the routine is blind: Q1 NOT EVALUABLE.
- **MUTATE (must bite)**: take the law off the clock in C5 (|grad Phi - grad chi|^2 in place of |grad(psi - chi)|^2,
  FLH1's MT3 inverse). The routine must then return "is not the charge" (X - N = the phantom). If the word does not
  change, Q1 NOT EVALUABLE.
- **Lean**: `ZBS2.lean` certifies the linear identity (Phi equation + N's definition => Lap Phi = K(rho_b + N)) over Int
  with omega, plus the fall-back numbers (D_3 max 0.0681 < 1, short 8.28x as 0.1208 x 8.28 ~ 1); exit 0.
  `ZBS2_MUTATE.lean` states the law-off-clock version of the identity, which is false; exit 1.

Guess before any number: Q1 PHANTOM IS THE CHARGE on both footings (the law term's psi = Phi - xi-dot puts the same
term in the Phi equation and in dL/d(xi-dot)); Q2 then NOT EVALUABLE (moot).
