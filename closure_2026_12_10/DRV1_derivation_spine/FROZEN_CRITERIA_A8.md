# DRV1 addendum A8: frozen criteria (AQUAL existence, discrete first)

Carl's decision (2026-12-10). Written before any proof of A8. Information only: adopts nothing, changes no gate word.
kappa = 1/2, X = 5.41 and L* stay FITTED. Footings never pooled.

## 1. Question

A7 read the record: form B's action is AQUAL, so S10c-disc's residual is AQUAL 3-D existence. A8 attacks it by the
direct method, discrete first: the lattice functional
  E(u) = sum_k w_k f(|G_k u + g_k|) + <c, u>,   f(t) = F(t^2) = t^2 - 2 t + 2 log(1 + t)   (t >= 0)
on u in R^N (interior unknowns; Dirichlet data in the offsets g_k), with G_k : R^N -> R^d linear (cell or face
gradients, scaled by 1/a0), w_k > 0 (volume times a0^2/(8 pi G)), c the cell masses. Injectivity of u -> (G_k u)_k is
the discrete Dirichlet Poincare condition (no nonzero u with all lattice gradients zero).

## 2. Proof targets (module DRV1/Lattice.lean)

- L1 profile: f strictly convex and strictly increasing on [0, inf) (f'(t) = 2 t^2/(1 + t), F''-positivity's
  radial form); f(t) >= M t - (M + 2)^2/4 for every M (superlinear growth); f(|v|) = Fabs(|v|^2) (ELV1's extension).
- L2 midpoint: v -> f(|v|) is convex, strictly at v != w (Euclidean norm strictly convex).
- L3 existence (abstract profile h: continuous on [0, inf), superlinear): a global minimiser of E exists, with an
  explicit a-priori bound |u*| <= R.
- L4 uniqueness (abstract h: strictly convex + strictly increasing on [0, inf), injectivity): at most one minimiser;
  with L3, exactly one (form B's f).
- L5 EL: the minimiser satisfies, for every z, sum_k 2 w_k mu(|v_k|) <v_k, G_k z> + <c, z> = 0, v_k = G_k u + g_k,
  mu(x) = x/(1 + x) (the two-point-flux equations when d = 1).

## 3. Solvers (regression, `drv1_a8_regress.py`)

Reading before the run: QX4's aqual.py (QX8), PSR1's psr1_field.py and HLZ1's hlz1_core.py all use Picard iteration on
two-point face fluxes with mu evaluated on |grad| built from the face-normal difference AND an interpolated transverse
component. That transverse dependence is not differentiated, so their fixed point is NOT the critical point of a
lattice energy. HLZ1's `no_transverse` mode uses |grad| = |normal difference| on each face: its equations are exactly
L5's EL for the face (d = 1) lattice energy. QX17C is a 1-D spherical v3s solver with the stiffness term: a different
equation, not tested here.
- R1 HLZ1 no_transverse fixed point: complex-step gradient of the face lattice energy (written with DRV1's F) vanishes,
  max scaled |dE/du_c| <= 1e-12.
- R2 at R1's point, E(u* + delta) > E(u*) for random small delta (minimiser).
- R3 HLZ1 default (transverse) fixed point: the same scaled gradient, reported (expected >> 1e-12), and the field
  difference to R1 (a discretization difference, reported, not graded).

## 4. Words

- DISCRETE AQUAL PROVED if L1-L5 close: existence, uniqueness and EL of the lattice minimiser.
- Continuum: S10c-disc stays PROVED (PARTIAL); the residual is named exactly (H^1 / Sobolev space, Poincare,
  weak lower semicontinuity of the convex integrand, Rellich compactness, lattice-to-continuum convergence), none in
  Mathlib. Counts unchanged unless a continuum step closes.

## 5. MUTATE (predictions written in the script before the run)

- M1 non-convex profile: drop the strict-convexity hypothesis of the uniqueness theorem -> uniqueness and its users
  fail; existence survives.
- M2 drop the strict-monotonicity hypothesis -> uniqueness and its users fail; existence survives.
Control: unmutated copy, nothing fails.

## 6. Hygiene

LEAN_NUM_THREADS=2, peak RSS under 6 GB; no sorry; axioms only propext, Classical.choice, Quot.sound; ELV1's files
read-only; never ChainCert; lakefile.toml not committed; explicit-path commits; push by replay.
