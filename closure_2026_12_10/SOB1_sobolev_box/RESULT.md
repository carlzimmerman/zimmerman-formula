# SOB1 result: H^1_0 on a box by sine series; continuum AQUAL existence

Carl's decision (2026-12-10). Criteria 58408d4f18 (committed alone before any Lean); lakefile block a567bbdd00 (alone).
Information only: adopts nothing, changes no gate word, edits no DRV1 / ELV1 / ELV2 file. kappa = 1/2, X = 5.41 and
L* stay FITTED.

## Verdict

- **S2b CONTINUUM ON BOXES: PARTIAL.** On every box Q in R^d (any d, any side lengths), for any external field g in
  L^2(Q; R^d) and any source rho in L^2(Q), form B's continuum AQUAL functional
  S[u] = int_Q (a0^2/(8 pi G)) F(|grad u + g|^2/a0^2) dx + <rho, u> has **exactly one minimiser** in H^1_0(Q), and the
  minimiser satisfies the **weak Euler-Lagrange equation** against every element of H^1_0(Q). Poincare and Rellich are
  proved on the way. All in Lean, zero sorry, standard axioms only.
  Named residual (why not PROVED): `test_mem_H10`, the completeness of the Dirichlet sine system, which is what puts
  ELV1's C^1 test functions inside the H^1_0(Q) built here. With it, a C^1 minimiser is ELV1-stationary and a C^2
  minimiser solves div(mu grad phi) = 4 pi G rho pointwise (proved conditionally, `aqual_stationary_ELV1`,
  `aqual_strong_ELV1`).
  Outside this word, still open for row S2b: regularity (is the minimiser C^1 / C^2?), and domains other than boxes.
- **S14b H-W / H-R / H-T: NOT DISCHARGED (box analogue PROVED), all three.** The box / Dirichlet / real versions are
  proved: the embedding is bounded with a spectral gap, pointwise bounds on H^-1 integrate to delta <= T <= K^-1, and
  the weak problem has exactly one solution (Lax-Milgram). G8b's own statements are on a graded spherical shell with a
  Neumann inner face, over complex Hilbert spaces, so `Cont_chain` cannot be fed these. This was predicted in the
  criteria.
- Spine counts unchanged (26 PROVED, 2 POSTULATE, 1 FITTED, 5 OPEN). `SOB1_SPINE_PATCH.md` narrows the S2b and S14b
  residuals. It is for DRV1 to apply, and is not applied here.

## What was built (Lean library SOB1, 10 modules, 1815 lines, 139 theorems)

H^1_0(Q) is V = l^2(modes), written in gradient coordinates a_k = sqrt(lambda_k) c_k with
lambda_k = pi^2 sum_i (k_i/L_i)^2. Grad and U turn V into fields through the sine basis. No general Sobolev theory is
used.

| target | Lean | content |
|---|---|---|
| T1 | `Box.phi_inner`, `Box.phi_orthonormal` | phi_k = prod_i sqrt(2/L_i) sin(k_i pi x_i/L_i) orthonormal in L^2(Q) (1-D integrals `integral_sin_sin`, `integral_cos_cos`; Fubini via `Measure.restrict_pi_pi` + `integral_fintype_prod_eq_prod`) |
| T2 | `Box.grad_inner`, `Box.grad_orthonormal` | e_k = grad phi_k / sqrt(lambda_k) orthonormal in L^2(Q; R^d) |
| T3 | `Box.phi_face_zero`, `Box.phi_partial` | phi_k = 0 on every face; its i-th partial derivative is T2's i-th component (the classical gradient) |
| T4 | `Box.Grad_hasSum`, `Box.U_hasSum`, `Box.Grad_norm` | Grad a = sum a_k e_k (isometry), U a = sum (a_k/sqrt(lambda_k)) phi_k: every element is an H^1-limit of sine polynomials vanishing on the faces |
| T5 | `poincare_l2`, `Box.poincare` | int u^2 <= lambda_min^-1 int abs(grad u)^2, lambda_min = pi^2 sum L_i^-2 |
| T6 | `rellich_l2`, `Box.rellich` | U is a compact operator: operator-norm limit of finite-rank truncations, error <= M^-1/2 (`lam_sublevel_finite`: lambda_k -> infinity) |
| T7 | `exists_min` (abstract), `Box.aqual_exists` | direct method: coercivity, coordinatewise (Tychonoff) extraction with a tail estimate, `weak_extract`; weak lower semicontinuity = the pointwise subgradient inequality passed through the weak limit |
| T8 | `unique_min`, `Box.Phi_strictMid`, `Box.aqual_unique`, `Box.aqual_existsUnique` | strict midpoint convexity of v -> f(abs(v)) (DRV1.LAT.mid_lt) integrated; equality of integrals forces equality a.e. |
| T9 | `EL_of_min`, `Box.Phi_line`, `Box.aqual_weak_EL` | int <(1/(4 pi G)) mu(abs(w)/a0) w, Grad z> + <rho, U z> = 0 for all z in V, w = Grad a + g (differentiation under the integral, nulls included via ELV1's Fabs) |
| T10 | `Box.aqual_stationary_ELV1`, `Box.aqual_strong_ELV1`, `Box.Df_gradVec` | under `TestMemH10` and a C^1 (C^2) representative: ELV1's `StationaryU` (ELV1's pointwise field equation) |
| T11 | not attempted | Galerkin -> continuum convergence (optional stretch) |
| S14b | `Box.bw_bounded`, `Box.spectral_gap`, `Box.bt_lower`, `Box.bt_upper`, `Box.bt_symm`, `Box.br_existsUnique` | box analogues of H-W, H-T, H-R |
| MUTATE | `no_min_linear`, `Box.no_min_zero_profile`, `Box.flat_not_convex`, `Box.flat_two_minimisers` | profile 0: no minimiser; flat non-convex profile: two distinct minimisers |

Growth (checked in Lean, `Coef.Pf_le`, `Coef.Pf_ge`): (c/a0^2) abs(w)^2/2 - 2c <= P(w) <= (c/a0^2) abs(w)^2. The deep
regime's cubic small-field growth sits below the quadratic bound, so the functional is finite and coercive on H^1_0
itself. No W^{1,3} is needed, as the criteria anticipated.

## Hygiene

- `lake build SOB1` (LEAN_NUM_THREADS=2; lake 4.34 has no -j): clean rebuild of the 10 SOB1 modules in 29.5 s, peak
  RSS 3.07 GB (`sob1_build.out`). Zero sorry. Warnings are style-linter only.
- `#print axioms`: 48/48 targets = [propext, Classical.choice, Quot.sound] (`sob1_axioms.lean`, `sob1_axioms.out`).
- MUTATE (`sob1_mutate.py`, `sob1_mutate.out`): M-C control exit 0 / mutant exit 1; M-V control exit 0 / mutant exit 1;
  ALL AS PREDICTED. Both mutants break at their first tactic (see DEPARTURES D3). The substantive evidence is the
  library witnesses in the last row of the table.
- Imports DRV1.Lattice, ELV1.Domain3 (read-only); never ChainCert.

## The residual, stated precisely

`TestMemH10 B`: for every eta with ELV1's `IsTestU B.Q eta` (C^1, compact support in Q) there is b in V with
U b = eta and Grad b = grad eta a.e. This is a classical fact. Route not formalized here: Mathlib's
`mFourierBasis` (Hilbert basis of L^2 on the unit torus), the odd reflection of eta across each face (2^d sign
patterns), giving Parseval for the sine system, and integration by parts on the box (ELV1's `ibpU`) for the gradient.
