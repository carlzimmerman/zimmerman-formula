# FMC2 departures

All were found after the criteria were committed (origin f055f831fa), during the build or the run. None changes an L1,
L2 or H word.

## D1 (found by the run; a code fix): the numeric route's Phi and Phi' must come from one interpolant

- **What happened.** The first run interpolated Phi linearly but took Phi' from `np.gradient`. The two are not
  derivatives of each other, so the chi equation accumulated a spurious delta Q of 2.4e-7.
- **The fix.** The final code uses one cubic spline for Phi and that spline's exact derivative.

## D2 (MATERIAL to the frozen word): the second route cannot be met in double precision

- **What the check needs.** The criteria ask that, from delta Q = 0, |delta Q| / |Phi| stay <= 1e-10. They also ask
  that, from delta Q = 1e-6 Phi, a^3 rho_Q stay constant to 1e-8. delta Q is formed as chi_t - Phi, from numbers of
  order 1.
- **Why double precision cannot reach it.** The integrator's absolute floor is about 1e-10 in chi_t - Phi (DOP853,
  rtol 1e-13). So the first line sits on the floor: it reads 1.7e-10. In the second, delta Q decays by up to 1e9 as B
  grows, which takes it below the floor; the drift reads 1.9e2.
- **What higher precision would cost.** It needs about 23 significant digits. A 30-digit mpmath Taylor integration did
  not finish one mode in 300 s. The 40-digit run was stopped.
- **Frozen consequence.** A check failed as frozen, so the run prints NO VERDICT on both footings. The words are read
  beside it, under D2. This follows the record's practice (FMC1 D1, TAE1 D1, KSI1 D1).
- **Under D2.** The same Euler-Lagrange equation is integrated in its well-conditioned variable u = chi_t - Phi:
  B u' + B' u = 0 in ln a, with B = a^3 mu_K^2 + a k^2.
  - u = 0 stays exactly 0 in all 12 modes.
  - From u = 1e-6, a^3 rho_Q drifts by at most 3.1e-12 (line 1e-8).
  - It is the same equation, integrated without cancellation. So it checks the integration of the conservation law,
    not the derivation of that law. The derivation is checked by L1's sympy Euler-Lagrange step and by KA-metric /
    KA-W.

## D3 (MINOR): the printed Euler-Lagrange equation in u shows only its mu_K^2 part

- The printed form takes u as a function of t only, so the k^2 term drops out of the string.
- The integration carries the full bracket through B = a^3 mu_K^2 + a k^2.

## D4 (MINOR): L1's word is read from a grid plus the kappa_U < 1 condition

- The word combines a grid of (mu_K, k) values with the condition kappa_U < 1; it is not a symbolic proof.
- For kappa_U < 1 and mu_K >= 0 the bracket mu_K^2 + (1 - kappa_U) k^2 / a^2 is a sum of non-negative terms, positive
  for k > 0. The grid only confirms it.

## D5 (MINOR): some of L2's substitutions are zero by construction

- At P = 0, Pi = 0 everywhere, so the D F' term and lambda's gamma part vanish by construction.
- The substantive substitutions are W'(0) = 0, F'(0) = 0 (the blend's pure Pi^6 branch), T^Q, T^W, T^P's gamma part at
  Q = 1, and U(0) = dU/d|A|(0) = 0.

## D6 (review, MATERIAL to how D2 reads): D2's "well-conditioned form" is circular

- It integrates u' = -u B'/B. That is the analytic conservation law d(B u) = 0 rewritten as an ODE.
- So "u = 0 stays exactly 0" is guaranteed, and the 3.1e-12 drift only checks the integrator. It does not rescue the
  frozen check, and NO VERDICT stands.
- **The independent second route is the review's.** It linearised E3 of PAPER70 directly:
  - rho_Q = div P / Q + mu_K^2 dQ / K, with div P = -lap dQ / (a^2 K);
  - n.grad gives a^-3 d_t(a^3 rho_Q).
  - This reproduces L1's Euler-Lagrange equation exactly at kappa_U = 0, by a different path (the field equation, not
    the reduced Lagrangian).
- It also checked the metric response at linear order. The clock's only stress there is delta rho = rho_Q; its momentum
  density, anisotropic stress, T^W and P.A terms are second order. So the Poisson equation gets + rho_Q, which is zero
  when C_k = 0, and treating Phi as external is safe.

## D7 (review): an assumption L1 needs, stated

- The general linear solution is delta Q_k = C_k / (a^3 B_k). It never grows: it decays as 1/a at mu_K = 0. So no
  growing mode is missed.
- L1's "delta Q = 0" assumes C_k = 0, the perturbative counterpart of I0 = 0. Nothing in the action forces C_k = 0; it
  is a statement about initial conditions.
- The quadratic action has no (grad chi)^2 term, so the clock has zero sound speed. A static mode chi_0(x), the clock's
  initial velocity, is unconstrained at linear order. It is harmless there, but it decides where the congruence folds.

## D8 (review): what L2 is

- L2 is an analytic identity. Q = 1 gives l = ln Q = 0, so A = 0 identically. W'(0) = F'(0) = F(0) = W(0) = 0,
  U(0) = U'(0) = 0, and N = 1/Q = 1 gives lambda = 0.
- The sympy lines confirm those elementary limits. Several substitutions (E1, lambda, D F', rho_Q's divergence) are
  zero by construction. L2 is not a certified substitution into E1-E3.
- "Exact while single-valued" rests on the standard existence of Gaussian-normal (synchronous) coordinates up to the
  first caustic.

## D9 (review): the scope of the words

- **"The web" means the linear, single-stream web.** The clock's flow is a pressureless potential flow driven by
  -grad Phi (chi-dot = Phi, Zel'dovich-like). It folds wherever the cold flow shell-crosses: walls and filaments as
  well as haloes.
- **The L1 GEODESIC word holds for the quartic-onset barrier,** S = y^4 / (1 + y^4). That is not v0, and it is not
  adopted.
- **For v0 above z_1:** the chi kinetic coefficient mu_K^2 + (1 - kappa_U) k^2 / a^2 is negative for every k > k_0. It
  is ghost-signed on all short scales, not degenerate at one k. At z = 1 with mu_K = 0.1 per Mpc, k_0 is about
  0.02 per Mpc, so essentially every web scale is affected for every z > 0.0097.
- kappa_U assumes a_b and v_b are fixed in z. If a0 tracks rho_DE(z), z_1 shifts slightly.
- **The twins are weak.** T-kappa calls the same function that gives v0's word, and the GEODESIC test hard-codes
  kappa_U < 1. Both are disclosed. The words rest on the sign of a sum of non-negative terms.
