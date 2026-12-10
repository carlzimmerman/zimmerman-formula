# FPC1 addendum A12 (JEANS): the dispersion relation derived from A6's equations (FROZEN CRITERIA)

Lane FPC1, addendum A12, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED. The cold component is cold dark energy. Committed alone, before any A12
Lean file or number exists.

## Question

A6 proves the Jeans sign only as algebra: `jeans_iff_sq_plus` takes W2 (k^2 + mu^2) = -(sq sigma K N0 mu^2) as a
hypothesis, and the linearisation that produces it is sympy-only (`fpc1_a6_expand.py` Part C). Derive it in Lean from
A6's own definitions: `vel`, `psiG`/`psiF`, `Nch`, the continuity residual d_t N + d_x(v N) (= s_t EL_xi, A6
`charge_velocity`), the Poisson residual Phi_xx/K - rho_b - N (= EL_Phi, A6 `phi_source_general`), and `dust_euler`.
Where this brief and A6 differ, A6 wins and the result says so.

## Targets (`FPC1_A12.lean`, namespace FPC1A12, imports FPC1_A6 and targeted Mathlib modules only)

- J1 exact expansion: background xi0 = c t, Phi0 = P0 (constants), uniform charge N0 = -mu^2 (P0 + s_t c)/K, zero
  velocity, rho_b constant; fields f0 + eps f1 with smooth f1. Prove from the definitions that each residual is a
  polynomial in eps with R1 explicit (the linearised operator) and R0 = 0 on the background (Poisson: R0 = 0 iff
  rho_b = -N0, the uniform-source subtraction, an ASSUMPTION). Any restriction on chi is a named hypothesis.
- J2 plane waves cos/sin(k x - w t), real amplitudes: R1 = 0 for all (t, x) iff an explicit linear system; a
  non-trivial solution iff the dispersion relation. If real w cannot reach W2 < 0, a second real family with growth
  factor exp(gamma t) is added (W2 = -gamma^2) and reported as a departure.
- J3 the relation is exactly the hypothesis of `jeans_iff_sq_plus` (sigma value stated); composed theorem without the
  dispersion hypothesis: for N0 > 0, K > 0, mu != 0, growth iff s_q = +1.
- J4 the crossover wavenumber from J2's relation; say whether it reproduces "Jeans wavenumber = mu at any density".
- MUTATE twins under `mutate/` (each must FAIL on the planted claim): J-M1 linearised continuity without the N0 v_x
  term; J-M2 growth claimed for the slipped composite (s_q = -1); J-M3 the opposite of what J4 proves about the
  N0-dependence of the crossover. Output `fpc1_a12_mutate.out`.
- `#print axioms` of every declaration into `fpc1_a12_axioms.out`: only propext, Classical.choice, Quot.sound;
  sorryAx = NOT PROVED; no sorry, axiom, native_decide.

## The word

- JEANS RELATION DERIVED iff J1, J2, J3 hold with standard axioms, 0 sorryAx, twins failing.
- PARTIAL otherwise, with the exact list (for example J2 only for a restricted law part).

## Scope that the result must state

This is the linear response of A6's 1+1 weak-field Lagrangian system about a uniform background. The background
subtraction is the standard one and is an assumption. The nonlinear evolution, 3+1 and the covariant theory are not
covered. It derives nothing about rule 6.

## Files

FROZEN_CRITERIA_A12.md, FPC1_A12.lean, mutate/FPC1_A12_MUTATE_M1/M2/M3.lean, fpc1_a12_axioms.out,
fpc1_a12_mutate.out, build_a12.sh, RESULT_A12.md. No other file is edited.
