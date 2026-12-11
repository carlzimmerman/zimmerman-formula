# CTS1 frozen criteria: a clock-time stiffness, re-graded on the action's own linear dynamics

2026-12-10. Frozen before any CTS1 Lean file, script or graded number. Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; not theory closed.
Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 /
alt 1.1312e-10 m/s^2, never pooled. No LCDM input: the record's framework-native background and raw PR4 lensing.

## 0. Why this lane

Lane DJN1 (addendum A1) wrote the record's 1+1 weak-field Lagrangian with the stiffness as a function of the clock's
phase, m(theta) = mu(theta)^2, and proved its equations for any smooth clock. It then CITED the record's closure of
time-only switches (SV5: A.R11 against A.R12; requirement sheet SLR1 section 4) without re-grading it.

The cited closure was graded with a single-fluid pressure term: the growth solver it reused multiplies the cold
fluid's self-coupling by 1 - (k / (a k_J))^2 (QX7 iter_3 `solve_gen`), which changes sign at k_phys = k_J and has no
lower bound. The equations DJN1 A1 proved contain the law's field P as well. With EL_P on shell at linear response
(W'(P) = K P) the clock's acceleration is sourced by rho_b + rho only (`eom_linear`), the charge N = rho + P_x is the
source of Phi whatever carries it (`EL_Phi_m`), and at constant stiffness S_xx - mu^2 S = K N (`helmholtz`). So in
the action's own linear dynamics a mode's self-coupling is m / (k_phys^2 + m), which lies in (0, 1] and never changes
sign. The two growth laws differ, so the cited closure has to be re-graded. This lane does that and nothing else.

Disclosed: before freezing, the lead ran one scratch estimate (rough two-fluid growth on an LCDM-like background,
not the record's harness). It gave T^2(z = 0) of 0.986 / 0.929 / 0.880 at k = 0.2 / 0.5 / 0.7 per Mpc for a step to
mu = 1 per Mpc at z 0.5, and 0.967 / 0.881 / 0.829 for a step to 0.5 per Mpc. Those numbers are not results.

## 1. The term

L = -rho S - K rho^2 / (2 m(theta)) + P d_x S - W(P) - Phi_x^2 / (2 K) - rho_b Phi, S = theta_t + theta_x^2 / 2 + Phi
(DJN1_A1.lean `Lm`; at constant m and K = 4 pi G it is the record's Lagrangian, `Lm_const_eq`). Nothing else is added.

## 2. Lean targets (file CTS1.lean, imports DJN1_A1; no ChainCert, no bare Mathlib)

- L1 (general Helmholtz): for any m(theta) with m != 0, linear response W'(P) = K P, EL_rho at the event and EL_P near
  it along x: S_xx - m(theta) S = K N.
- L2 (carriers): with the same hypotheses rho = -(m(theta)/K) S and P_x = S_xx / K, and the clock's force law is
  DJN1 A1 `eom_linear` (restated, not re-proved by definition).
- L3 (mode): for constants m > 0, k, n, K != 0 the fields N = n cos(k x), S = -(K n / (k^2 + m)) cos(k x) solve
  S_xx - m S = K N; the cold share is c = m / (k^2 + m) and the law's share is k^2 / (k^2 + m); c + share = 1;
  0 < c <= 1. Beside it, the sign statement: the single-fluid factor 1 - k^2 / m is negative whenever k^2 > m,
  while c > 0 for every k.
- L4 (growth never stops): for f_b, f_c > 0 with f_b + f_c = 1 and 0 <= c <= 1, the source matrix
  [[f_b, f_c], [f_b, c f_c]] (rows: baryons, clock) has a root lam of lam^2 - (f_b + c f_c) lam - f_b f_c (1 - c) = 0
  with f_b <= lam <= 1, and lam = 1 if and only if c = 1.
- Twins (must fail on the planted claim, exit 1, no import error): M1 claims S_xx + m S = K N; M2 claims the cold
  share exceeds 1; M3 claims lam = 1 at c = 0; M4 claims the clock's force is sourced by rho_b + N.
- `#print axioms` on every theorem: propext, Classical.choice, Quot.sound only; sorryAx count 0.

## 3. Numbers (one thread, nice 15; reuse the record's harness read-only)

Harness: SV5's loaders (`sv5_common.load_growth`: QX3 iter3 background, QX7 iter_3 `solve_gen`, PR4 lensing
`limber_ratio`, `best_amp_chi2`, line `I2.DCHI2_LINE`). Stiffness convention: k_J = mu (physical, per Mpc),
lambda = 2 pi / mu.

- Arm J (known answer K0): the solver unchanged. Must reproduce SV5's T0.2 table (`sv5_t0.json`) to 1e-9 relative.
- Arm S (the lane's arm): the same solver with ONE change, the cold row's self-coupling 1.5 Omega_d (1 - jeans)
  replaced by 1.5 Omega_d / (1 + jeans), jeans = (k / (a mu(a)))^2. The baryon row and the cold row's baryon term
  are unchanged (baryons and light feel all of N; the clock feels rho_b and the cold share).
- Histories. (i) Steps: dust for z >= z_s, mu_L below; z_s in {0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0};
  lambda_L in {1, 3, 2 pi, 2 pi / 0.765, 10, 20, 30} Mpc. (ii) E-host: dust for z > 0.5, the host bound below, for each
  traced host bound and footing. (iii) Power laws in cosmic time: mu = mu_host (t(z 0.5) / t)^q, q in {3, 4, 6}, with
  mu(z 2) >= 17.02 checked. (iv) Forest floor (reported): mu = 17.02 at z >= 2, log-linear in ln a to mu_host at z 0.5.
- Host bound, traced before any graded number: OSP2 T1 gives mu <= 1.00 / 0.765 per Mpc in KiDS host wells at
  z 0.1-0.5 (MK1); SV5 T0.3 gives lambda_J >= 20 Mpc. Trace both to their sources, state each as mu, say why they
  differ. Both are graded; the stricter one governs the lane word.
- Gates. G-H5: PR4 lensing dchi2 (amplitude treated exactly as SV5 T0.2) <= `I2.DCHI2_LINE`.
  G-H6: T^2(k = 1 h/Mpc, z 0) >= 0.835 and sigma8 loss <= 1 % (sheet row H6, A.R34; trace the source lane and use its
  method; if it cannot be reproduced, report the T^2(k) table and grade that part NOT GRADED).
  Forest and earlier bounds (mu >= 17.02 at z 2-3, >= 198.25 at z 3400, >= 8.89e6 at BBN) are taken from OSP2 T1 as
  given; say whether each was itself derived with the single-fluid term.
- Checks. K0 above. K1: mu = dust gives dchi2 0 and T^2 = 1 in both arms. M-mono: on the step grid T^2(k, z 0) does
  not fall when mu_L rises or z_s falls (so E-host is the best case of its class for G-H6); report pass or fail.
  MUTATE: arm S with the planted single-fluid factor must reproduce arm J.

## 4. Words (frozen; canonical and alt separately)

- ORIGINAL REASON: **DOES NOT SURVIVE** if arm S passes G-H5 for lambda_s = 20 Mpc switched at z_s = 0.5 (the cited
  contradiction A.R11 against A.R12); otherwise **SURVIVES**.
- Lane: **WINDOW OPEN (linear response)** if E-host under the stricter host bound passes G-H5 and G-H6;
  **WINDOW OPEN ONLY UNDER THE WEAKER HOST BOUND** if it passes under one bound and fails under the other;
  **CLOSED ON THE ACTION'S LINEAR DYNAMICS (gate named)** if E-host fails under both. If K0 fails or the harness
  cannot be loaded: **NOT EVALUABLE**.
- Lean: **SPLIT GROWTH LAW PROVED** if L1-L4 compile with standard axioms and all four twins fail on the planted
  claim; otherwise name what is missing.

## 5. What no word here can mean

A WINDOW OPEN word is a statement about linear growth and lensing only. It does not say that a dust halo formed
before the switch relaxes to the law's layout, that the charge supply is met, that clusters or the Bullet pass, or
that the linear response holds where the web's field nears a0 (the quadratic term W'(P) - K P is not graded). It
adds a fitted switch history (at least one new number) and derives nothing. Rule 6 stays an input.
