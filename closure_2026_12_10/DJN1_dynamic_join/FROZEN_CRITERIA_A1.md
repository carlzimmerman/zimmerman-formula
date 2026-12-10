# DJN1 addendum A1: the join's equation of motion, energy, supply, and a clock-time stiffness (frozen criteria)

Carl's decision (2026-12-10). Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* stay
FITTED. Footings never pooled. Cold dark energy is a gravitating field component. Committed alone, before any Lean or
number of this addendum. Appends to lane DJN1; edits no existing file of the lane except append-only blocks in
`RESULT.md` and `DEPARTURES.md`.

## Disclosure (read before freezing)

DJN1's own result and Lean file; the record sweep of the junction lanes (XJ1, BJ1, TFD1, OUT1, JCL1, CKC1, FLH1,
ZBS1-3, KSD1, CSD1, HRE1, HRE2, NED5, MSE1; BHS1 A1 and A2); SLR1's requirement sheet (time-only switches closed by
SV5, rows A.R11 against A.R12). By-hand derivation with computer algebra, before freezing, of every target below from
the record's Lagrangian (JSS1 MEMBERS.md line 27) with the stiffness written as a function m(theta) = mu(theta)^2 of
the clock's phase: the four residuals came out 0. So the targets are expected to hold; the test is whether Lean closes
them from the Euler-Lagrange expressions with standard axioms. Not blind.

## Setting

L = -rho S - K rho^2 / (2 m(theta)) + P d_x S - W(P) - Phi_x^2 / (2 K) - rho_b Phi, S = theta_t + theta_x^2 / 2 + Phi,
v = theta_x, N = rho + P_x. Constant stiffness is the case m' = 0. Every statement is for an arbitrary smooth clock;
no stationarity unless a target says so.

## Targets (`DJN1_A1.lean`, namespace `DJN1A1`; may import `DJN1`)

- **T1 (clock-time stiffness: lock and source).** With m(theta) in place of mu^2, by jet-slot derivatives:
  EL_rho = -S - K rho / m(theta); EL_theta = N_t + (N v)_x + K rho^2 m'(theta) / (2 m(theta)^2). So on shell
  rho = -(m(theta) / K) S at every event, and N_t + (N v)_x = -m'(theta) S^2 / (2 K): the clock charge is conserved iff
  m' = 0 or S = 0 there.
- **T2 (a clock-time stiffness is a time-only switch on a held zone).** If v = 0 on an open box then theta has no
  x-dependence on the box, so m(theta) takes one value across the box at each time, and
  rho_x = -(m(theta) / K) Phi_x there. In general rho_x = -(m / K) S_x - (m'(theta) v / K) S.
- **T3 (energy law; no outlet).** With H = N v^2 / 2 + N Phi + K rho^2 / (2 m(theta)) + W(P) + Phi_x^2 / (2 K)
  + rho_b Phi and F = -N v theta_t - S P_t - Phi_x Phi_t / K:
  H_t + F_x = Phi d_t rho_b - (EL_theta theta_t + EL_rho rho_t + EL_P P_t + EL_Phi Phi_t) as an identity for all
  smooth fields; so on shell H_t + F_x = Phi d_t rho_b, for constant and for clock-time stiffness alike. The only
  source of energy is the baryons' changing density.
- **T4 (the join's equation of motion).** On shell of EL_P and EL_Phi, for any motion:
  d_x (v_t + v v_x) = -K (rho_b + rho) + (W''(P) - K) P_x. Corollaries: (a) with the linear response W'(P) = K P the
  phantom part of the charge exerts no force on the clock, and with constant mu the Helmholtz form
  S_xx - mu^2 S = K N holds; (b) on a held box (v = 0) the law in differential form:
  K (rho_b + rho) = (W''(P) - K) P_x.
- **T5 (supply bound).** Pure calculus lemma and its reading: if g is continuous, F is C^1 and g + F' >= 0 on
  [a, b], then the integral of g over [a, b] is >= F(a) - F(b). Reading: with N >= 0 on [x_m, x_e] at a time (taken
  as a hypothesis; it is what advection of non-negative cosmic data gives, CITED not proved), and the clock in free
  fall at x_e (S_x = 0 there, W' vanishing only at 0, so P(x_e) = 0): the cold charge between x_m and x_e is at least
  P(x_m). State the weighted form too (g = r^2 rho, F = r^2 P) as the same lemma.
- **MUTATE twins** under `mutate/` (each must fail on the planted claim): (A1-M1) charge conserved for m' != 0 with
  S != 0; (A1-M2) the energy law with the baryon work term dropped while rho_b changes; (A1-M3) T4 with the phantom
  self-term dropped for W'' != K; (A1-M4) the supply bound with the inequality reversed.
- `#print axioms` of every declaration (`djn1_a1_axioms.out`): propext, Classical.choice, Quot.sound only; 0 sorryAx.

## Numbers (`djn1_a1_numbers.py`, light; SI, both footings where a0 enters)

1 / mu and pi / mu in kpc for mu = 0.765, 1.00, 5.62, 7.08, 17, 198, 8.89e6 per Mpc (the record's bounds; cite file
and line for each). Relative charge change per e-fold of m: (c_s / c)^2 / 2 at c_s = 13, 80, 300, 400 km/s. The
law's phantom mass C_0 = [sqrt(B^2 + 4 B A) - B] / 2, A = a0 R^2 / G, at R = 30, 99.5, 300 kpc for B = 6e10 solar
masses (illustrative; the supply bound says at least this much cold charge sits between R and the free-falling zone).
Control K0: C_0 satisfies the law g_N = g^2 / (a0 + g) to 1e-12. MUTATE: a0 doubled must move C_0 / B.

## Words (frozen)

- **JOIN EQUATIONS PROVED** iff T1 to T5 hold with standard axioms, 0 sorryAx and the four twins failing. PARTIAL with
  the exact list otherwise.
- **CLOCK-TIME STIFFNESS = TIME-ONLY SWITCH (PROVED on held zones; the record's closure of time-only switches CITED)**
  iff T1 and T2 hold. The closure itself is the record's (SLR1 REQUIREMENTS.md line 56; census_A.md row R12 against
  R11), not re-graded here.
- Fixed paragraph for the result: these are statements about the record's 1+1 weak-field Lagrangian for any smooth
  clock; the covariant reduction is cited, not proved; they do not evolve a forming galaxy and they say nothing past the
  first fold of the clock; rule 6 stays an input.

## By-hand guess

All of T1 to T5 close (90 %); T3 is the longest (a 20-term polynomial identity in jet slots; `ring` after unfolding).
The twins fail (95 %).
