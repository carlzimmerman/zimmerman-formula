**FPC1 A12 word: JEANS RELATION DERIVED (in A6's regime: chi not perturbed, its own equation not solved).**

# FPC1 addendum A12 (JEANS) RESULT: the dispersion relation derived from A6's equations

2026-12-10. Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA_A12.md`, committed alone first (b5b70c0b6c).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. The cold component is
cold dark energy. Lean only; no data, no solver, no network.

Files: `FPC1_A12.lean` (namespace FPC1A12, imports FPC1_A6 and targeted Mathlib modules; 74 declarations, exit 0, no
errors or warnings); `fpc1_a12_axioms.out` (every declaration [propext, Classical.choice, Quot.sound], 0 sorryAx, no
sorry / axiom / native_decide); `mutate/FPC1_A12_MUTATE_M1/M2/M3.lean` (each exit 1, `fpc1_a12_mutate.out`);
`build_a12.sh <tmp>` rebuilds FPC1_A6 and FPC1_A12 from source and writes both .out files.

## Scope

This is the linear response of A6's 1+1 weak-field Lagrangian system about a uniform background. The background
subtraction (rho_b = -N0) is the standard one and is an assumption. The nonlinear evolution, 3+1 and the covariant
theory are not covered. The reduction of the covariant clock scalar to this Lagrangian stays cited (A6 Part A,
sympy). It derives nothing about rule 6.

## What is derived

Background: xi0 = c t, Phi0 = P0, chi0 with chi0_xx = 0, uniform charge N0 = N0bg = -mu^2 (P0 + s_t c)/K, velocity 0.
Perturbation (`pert`): xi = c t + eps a, Phi = P0 + eps b, chi = chi0 + eps ell p1, p1 = b + s_t a_t, a and b smooth.

- J1 (exact, from A6's `Nch`, `vel`, `psiF`, `UF`; HasDerivAt only):
  `J1_continuity`: resC = d_t N + d_x(v N) = 0 + eps L1C + eps^2 R2C + eps^3 R3C, with
  L1C = d_t n1 + s_t s_q N0 a_xx and n1 = ((1 - ell) p1_xx - mu^2 p1)/K. Hypotheses: Sm a, Sm b, Sm chi0,
  chi0_xx = 0 everywhere; all reals free.
  `J1_poisson`: resP = Phi_xx/K - rho_b - N = (-rho_b - N0) + eps L1P + eps^2 (-n2), L1P = b_xx/K - n1. Same hypotheses.
  `L1C_is_deriv`, `L1P_is_deriv`: L1C and L1P are the eps-derivatives at eps = 0 of the residuals (so the linear
  operator is not a definition). `J1_EL_xi` (s_t^2 = 1): EL_xi = s_t resC (A6 `charge_velocity`); `J1_EL_Phi`:
  EL_Phi = resP (A6 `phi_source_general`); `J1_euler` (s_t^2 = 1): Euler residual 0 at every eps (A6 `dust_euler`);
  `vel_pert`: v = eps s_t s_q a_x. `background_continuity`: R0 = 0 always; `background_poisson`: R0 = 0 iff
  rho_b = -N0.
- J2: `J2_wave_iff` (k != 0, K != 0): for a = A1 cos(kx - wt) + A2 sin(kx - wt), b likewise with B1, B2: L1C = 0 and
  L1P = 0 for all (t, x) iff `WaveSys` (four explicit linear equations). `wave_disp` (k != 0, s_t^2 = 1, M - k^2 != 0,
  M = (1 - ell) k^2 + mu^2): a non-trivial real solution iff w^2 M = -(s_q K N0 (M - k^2)). `J2_growth_iff`,
  `growth_disp`: the same for a = exp(gamma t)(A1 cos kx + A2 sin kx), with W2 = -gamma^2.
- J3: `disp_is_A6_hyp`: at ell = 0 the relation is exactly W2 (k^2 + mu^2) = -(s_q * 1 * K * N0 * mu^2), the
  hypothesis of A6 `jeans_iff_sq_plus` with sigma = 1. `first_order_wave`, `first_order_growth`: the eps-derivatives
  of A6's residuals vanish for all (t, x) iff the linear system. `jeans_growth_sign` applies `jeans_iff_sq_plus`.
  **`jeans_derived`** (no dispersion hypothesis). Hypotheses: Sm chi0, chi0_xx = 0, s_t^2 = 1, s_q = 1 or -1, K > 0,
  mu != 0, N0bg > 0, rho_b = -N0bg, k != 0. Conclusion: (i) the background solves both residuals; (ii) a non-trivial
  growing mode with gamma != 0 solves the first-order equations iff s_q = +1; (iii) a non-trivial travelling wave
  solves them iff s_q = -1. So the covariant composite (-1, +1) (and (+1, +1)) grows at every k; the slipped
  composite (-1, -1) oscillates.
- J4: `rate_half_at_mu` (ell = 0, s_q = +1, K > 0, mu != 0, N0 > 0): W2 < 0 at every k (no sign crossover), the
  long-wave value is -K N0, and W2(k) = W2(0)/2 iff k^2 = mu^2, for every N0 > 0. `jeans_locked` (ell = 1, s_q = +1,
  same background hypotheses, k != 0, k^2 != mu^2): a non-trivial growing mode exists iff k^2 < mu^2, for every
  N0 > 0. The record's "Jeans wavenumber = mu at any density" is reproduced as a stability boundary only in the
  locked branch. In A6's regime (chi frozen) mu is the scale at which the growth rate halves, independent of N0.

## Twins (`fpc1_a12_mutate.out`)

- J-M1: eps-derivative of resC at 0 claimed to be d_t n1 alone (no N0 v_x term): exit 1, unsolved goal
  d_t n1 + s_t s_q N0 a_xx = d_t n1.
- J-M2: a growing mode for the slipped composite (s_q = -1) from `jeans_derived`: exit 1, goal False.
- J-M3: locked-branch crossover k^2 < mu^2 + K N0 (N0-dependent) from `jeans_locked`: exit 1, type mismatch.

## What is still cited or assumed

- The uniform-source subtraction rho_b = -N0 (assumption, named in `jeans_derived`).
- chi's response: ell = 0 (frozen) or ell = 1 (locked to the linear composite) is prescribed, not solved from
  EL_chi. chi0_xx = 0. S W_Q and the chameleon density are set to 0 (they enter neither N nor EL_xi nor EL_Phi).
- The 1+1 weak-field Lagrangian as the reduction of the covariant theory (A6 Part A, sympy); 3+1; nonlinear growth.

## Departures

1. sigma: the Lagrangian's Poisson source is +N for every (s_t, s_q) (A6 `phi_source_general`), so the derived
   relation is A6's with sigma = 1. A6's free sigma is a normalisation and is not derived here.
2. Real travelling waves give W2 = w^2 >= 0 only, so they cannot show growth. A second real family
   exp(gamma t) cos/sin(k x) (W2 = -gamma^2) is added, as the criteria allowed.
3. The brief wrote residual = R0 + eps R1 + eps^2 R2. The continuity residual is exactly cubic in eps (the term
   v N contains eps * eps^2 n2); R3C is given explicitly. The Poisson residual is quadratic.
4. The brief listed the dust Euler equation as one of the equations. A6's `dust_euler` makes it an identity of the
   composite, so its residual is 0 at every eps and it adds no condition. The unknowns are A6's fields (xi, Phi),
   not A6 `LinSys`'s amplitudes (n, v, psi, Phi). A6 wins on both points.
5. "Long waves grow": in A6's regime (chi frozen) growth holds at every k for s_q = +1, with rate
   K N0 mu^2/(k^2 + mu^2). A sign crossover at k = mu exists only in the locked branch (ell = 1), where the case
   k^2 = mu^2 itself (W2 = 0) is excluded by hypothesis because the elimination degenerates there.
6. The law-absent branch of A6 Part C (ii) drops the law term from the Lagrangian. Here it is reached through chi
   locked to the linear composite, which gives the same linear charge. That equivalence is at linear order only.

Information only. Adopts nothing. Changes no gate word.
