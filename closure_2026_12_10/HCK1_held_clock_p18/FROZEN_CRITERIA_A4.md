# HCK1 A4 — P18M H3: junction Lopatinskii, the Q < 1 sound speed, the reader layer (frozen criteria, 2026-12-11)

Committed ALONE, before any A4 script, Lean file or number. Carl's decision (2026-12-11): push the spine to a finish;
Lean certifies. Information only: adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and
L* FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; L* = 21.7 / 22.9 pc; mu_K
branches: constant 8.890e6 / 8.889e6 per Mpc, CTS1 1.00 / 0.765 per Mpc.

## 1. Read before this file (not blind)

- HCK1 A3 (3eea5d5dae): H3 NOT DECIDED. Screen GR; K(Q) symbol f = a(Q - 1)^2, c_s^2 = 1 - 1/Q, no-ghost
  coefficient a > 0; the J term (P eliminated at gamma_L = 0) gives omega^2 = a c_s^2 k^2/(a + c2 k^2), growth
  bounded by a(1/Q - 1)/c2. Junction, (A)'s own estimate and the W_g reader layer not done.
- HCK1 A2: P18M = (A) with mu_K^2 -> (1 - s) mu_K^2; step switch leaves a layer L_K = mu_K^2 (Q - 1)^2/(2K) at
  Sigma; outside, the clock obeys its natural boundary condition there.
- QX17: Q = sqrt(-g^{mn} d_m tau d_n tau), n = -d tau/Q, h = g + n n, A = -h.d ln Q, Pi = D.P - P.A,
  F = [max(Pi, 0)]^2/2, gamma_L = K L*^2/2, W(p) = (a0^2/K)[-p/a0 - ln(1 - p/a0)].
- CODEX rule-6 mixed_stationary (record): on a stationary tilted branch the clock equation gives
  b Pi = -mu Q (Q - 1), mu = mu_K^2/K, with y -> y(1 + gamma F'(y)) strictly increasing (b > 0); "On the branch
  Q > 1 ... Pi < 0". QX17 FRW: Qbar = 1 + I0/(2 mu_K^2 a^3). CODEX mixed_dbi_evolution: its solver accepts Q < 1;
  all its evolved cells had positive charge (a different action, KR1).
- Noted now, by hand (before any script): where Pi > 0 the F term adds gamma_L (D.dP)^2 to the P-sector, so the
  longitudinal P stiffness becomes H + gamma_L k^2 and the J regularisation k^2/(H + gamma_L k^2) is capped at
  1/gamma_L. If that holds, the Q < 1 clock mode grows at a rate proportional to k there. This is the hypothesis S1
  tests; it is not assumed.

## 2. Model (linear, frozen coefficients, high frequency)

Exterior of the screen: fields phi = delta tau, dP = (u_x, u_y), h (a scalar proxy for the lapse perturbation, with
Einstein proxy (sigma_E/(16K))(h_t^2 - |grad h|^2) on both sides). Background: clock rate Q0, P0 and A0 along the
normal x, flat. Quadratic Lagrangian, derived in sympy (not typed):
- K(Q): a(Q - 1)^2 expanded to second order with Q = sqrt((Q0 + phi_t)^2 (1 + h) - |grad phi|^2);
- P.A: dP.dA with dA = -grad(delta ln Q), delta ln Q = psi = (phi_t + Q0 h/2)/Q0;
- W: -(1/2)(H_l u_x^2 + H_t u_y^2), H_l, H_t > 0;
- F: -(gamma theta/2) dPi^2, dPi = div dP + P0 d_x psi - A0 u_x, theta = 1 where Pi0 > 0, 0 where Pi0 < 0.
Terms of lower differential order (P0 times second variations of A, the multiplier lambda n.P) are dropped and
listed; the high-frequency limit does not see them (checked by order counting in the script).
Parameter grid (dimensionless, frozen): a in {0.5, 2}, H_l in {0.5, 2}, H_t = 1, gamma in {0.5, 2}, P0 in {0, 0.7},
A0 in {0, 0.3}, Q0 in {0.8, 1.25}, sigma_E = 1, K = 1. Physical sizes are not needed for a symbol test.

## 3. Steps

- **S1 (item 2, bulk symbol outside).** Dispersion det M(omega, k) = 0 for theta = 0 and theta = 1, in 1+1 and
  1+2 (Sherman-Morrison check of k.(H + gamma k k)^-1 k = q/(1 + gamma q), q = k.H^-1 k). Growth
  G(k) = max Im omega. BOUNDED if sup_k G < infinity (record the bound), UNBOUNDED if G(k)/k tends to a positive
  limit. Check the J-mixing of phi and h cancels in the principal determinant.
- **S2 (item 2, does Q >= 1 hold where K(Q) is active?).** (a) FRW: Qbar - 1 > 0 for I0 > 0; today's size
  (3/2) Omega_c (H0/c)^2/mu_K^2 per branch and footing (Omega_c = 0.26, H0 = 67.4, stated as approximate).
  (b) The record's conserved comoving charge is D + Pi (mixed_dbi_evolution), not D alone: does continuity fix the
  sign of Q - 1? (c) The record's stationary relation: sign(Pi) = -sign(Q - 1) for b > 0, mu > 0, Q > 0 (Lean).
  (d) Beside, not graded: the static weak-field estimate Q - 1 = (Qbar - 1) - Phi/c^2 in a void with
  Phi/c^2 = +1e-5. **Q >= 1 HOLDS** only if a record bound gives it in every state outside the screen; otherwise
  **NOT SHOWN**. **J ABSORBS** if S1 is BOUNDED on every Q < 1 state the record allows; otherwise **J DOES NOT
  ABSORB (where)**.
- **S3 (item 1, junction).** Transmission problem at Sigma (x = 0): interior x < 0 the proxy h only (GR);
  exterior the S1 system. Junction data from the switch: h continuous; the h-flux jump from the total action
  (Israel, including the P-sector's dependence on d h through A) plus the layer term; the clock's natural boundary
  condition; where theta = 1 also the natural condition dPi = 0. Laplace-Fourier (s, eta); decaying modes from
  det M(lambda) = 0; Lopatinskii determinant Delta(s, eta) built from normalised mode vectors and rows scaled by
  their order. Counts checked (unknowns = conditions). **KL HOLDS** if Delta has no zero with Re s >= s0 for
  |(s, eta)| >= R0 with s0 independent of frequency (scan Re s-hat in [0.05, 1], R in {10, 100, 1000}, minimum
  |Delta-hat| not decreasing to 0 with R). Glancing points (Re s = 0) are reported beside the pure-GR transparent
  interface Delta_GR = -2 mu (mu = sqrt(s^2 + eta^2)), which also vanishes there. **KL FAILS (mode)** if zeros with
  Re s-hat > 0 persist as R grows.
- **S4 (item 3, reader layer).** For a static metric with general f(r) show in sympy whether r_g depends on f''' at
  Schwarzschild (d r_g / d f''' != 0). If it does, the switch (1 - sigma(Psi[g])) multiplying the K(Q) terms gives
  metric equations of order above two wherever sigma' f != 0, i.e. on Sigma unless L_K = 0 (Q = 1 there) or in a
  smooth switch band. State whether the layer is second order; if not, the reader is a background (non-dynamical)
  switch, and list what that costs (prior geometry, the Bianchi identity's demand on the clock stress at Sigma).

## 4. Words (H3)

- **H3 WELL-POSED (scope)** if S1 is BOUNDED or hyperbolic on every state the record allows outside the screen, S3
  KL HOLDS, and S4 is second order or the scope names the background switch.
- **H3 ILL-POSED (mode)** if S1 is UNBOUNDED on a state the record allows outside the screen (the record allows a
  state class when no record bound excludes it), or S3 KL FAILS.
- **H3 NOT DECIDED (step)** otherwise, naming the step.
A scoped WELL-POSED statement for the sector where the record's bounds hold is reported beside an ILL-POSED word.

## 5. Checks

- Lean: standard axioms only (propext, Classical.choice, Quot.sound), zero sorry. Targets: the record relation's
  sign; the capped J coefficient k^2/(H + gamma k^2) < 1/gamma; unbounded growth for c_s^2 < 0 with the cap;
  bounded growth without it; FRW Qbar > 1; the transparent-interface determinant -2 mu != 0 for mu != 0.
- MUTATE twin (Lean) must fail: bounded growth claimed with the cap; Q < 1 giving Pi < 0; -2 mu = 0 at mu != 0.
- sympy MUTATE: flip the record relation's sign (b Pi = +mu Q (Q - 1)) so Q < 1 sits on theta = 0; the S1/S2 word
  must change (it bites if the word moves).
- Lakefile re-read before any edit; compile with `lake env lean`, no lakefile edit planned.
- Peak RSS <= 6 GB.

## 6. Limits

Linear, frozen coefficients, a scalar proxy for the metric; no nonlinear estimate. Consistency or inconsistency of
a candidate says nothing about nature by itself. DRV1 patch written, not applied.
