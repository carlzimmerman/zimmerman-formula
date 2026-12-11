# SOB1 addendum A5 result: S2b on all of R^3

Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA_A5.md` (committed alone before any A5 Lean, 672dab0e5b).
Information only: adopts nothing, changes no gate word, edits no DRV1 / ELV1 / ELV2 file. kappa = 1/2, X = 5.41 and
L* stay FITTED.

## Verdict

| question | word |
|---|---|
| the exhaustion route (1)-(4) as proposed (box minimisers, uniform energy bound, deep-MOND tail) | **NO-GO (PROVED)** |
| S2b on R^3 (weak solution with decay) | **OPEN** |

In plain words:
- For any source with positive total mass, the AQUAL energy on R^3 has no lower bound. There are compactly supported
  potentials with energy below any number (`unbounded_below`). So the box minima tend to -inf as the boxes grow, and
  the uniform energy bound of step (1) is false.
- The deep-MOND tail |grad u| >= k/r of step (4) has infinite energy (`tail_infinite_energy`). The physical
  solution's field is not a finite-energy minimiser on R^3. Steps (1) and (4) are mutually exclusive.
- Both facts come from one estimate: near small gradients form B's energy is cubic, fB(t) ~ (2/3) t^3. A 1/r field
  then has energy density ~ 1/r^3, which integrates like dr/r, a logarithmic divergence. The source term has the same
  logarithmic weight, M log(R/R0), and opposite sign. Scaling the trial makes the source term win.
- This matches the pre-registered expectation in the criteria.

Hygiene:
- Lean, zero sorry: 6/6 targets use only the standard axioms (`sob1_a5_axioms.out`).
- Module `SOB1/R3.lean`. `lake build SOB1` exits 0, peak RSS 3.14 GB (`sob1_a5_build.out`).
- MUTATE: M-fB, M-tail and M-mass all AS PREDICTED (`sob1_a5_mutate.out`).

## Lean (E3 = EuclideanSpace R (Fin 3), density c fB(|grad u|/a0), fB = DRV1.LAT.fB)

- **`fB_bounds` (T1).** fB is nondecreasing on [0, inf), fB(t) <= (2/3) t^3, and fB(t) >= t^3/3 on [0, 1]. Each bound
  is proved by monotonicity from fB' = 2 t^2/(1 + t).
- **`radial_integral`.** The integral over R^3 of a radial function supported in |x| in [a, b] equals
  3 vol(B1) int_a^b r^2 phi(r) dr. This uses Mathlib's `integral_fun_norm_addHaar`, with vol(B1) kept symbolic
  (it is 4 pi/3).
- **`tail_infinite_energy` (T2).** Take any u with |fderiv u x| >= k/|x| for |x| >= R0. Over the shell
  R1 <= |x| <= R, with R1 = max(R0, k/a0), the energy is at least vol(B1) c k^3/a0^3 log(R/R1). Integrability is
  therefore impossible.
- **`trial_grad`, `trial_grad_zero`.** The trial u = -lambda psi(|x|) has |fderiv u| = lambda/|x| on the open shell
  and 0 inside the ball and outside the support. The derivative is computed from log|x| = (1/2) log|x|^2.
- **`unbounded_below` (T3).** Let rho vanish outside the ball of radius R0, with int rho = M > 0. For every C there
  are lambda > 0 and R > R0 such that:
  - the trial vanishes for |x| > R;
  - its energy density is integrable;
  - E(u) = int c fB(|fderiv u|/a0) + int rho u <= -C.
  The choice is lambda^2 = M a0^3/(4 vol(B1) c), so that E <= -(lambda M/2) log(R/R0).

## What this changes, and the route that remains

- DRV1's P2 cannot become a theorem on R^3 in its variational form. The R^3 problem is not a minimisation problem
  for M != 0.
- The physical statement is the field equation with the deep-MOND tail. It needs a renormalised formulation:
  - subtract the spherical solution with the same mass (DRV1's monopole split; the spherical case is PROVED, ELV1);
  - solve for the zero-mass remainder w. Its data rho - rho_sph has zero mass, so the log-divergent source term
    cancels;
  - the natural space is the homogeneous Orlicz-Sobolev space of the profile (cubic near 0, quadratic at large
    gradients);
  - existence would follow from the Browder-Minty theorem for monotone, coercive, hemicontinuous operators
    (Browder 1963; Minty 1962), using the strict monotonicity / co-coercivity already proved (ELV2, SOB1 A3).
  None of this is formalised: Mathlib has no Sobolev or Orlicz-Sobolev spaces on R^3. The R^3 word is OPEN.
- The obstruction is specific to M != 0. For a zero-mass source the trial's source term vanishes, and the
  argument gives no lower-bound failure. That case is not proved here.
- Boxes are unchanged. On every box, A1-A3's minimiser exists and satisfies the field equation. The box minima
  diverge to -inf only as the box grows.
