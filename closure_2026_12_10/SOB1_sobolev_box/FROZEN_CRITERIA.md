# SOB1: frozen criteria (H^1_0 on a box by sine series; continuum AQUAL existence)

Carl's decision (2026-12-10): close the honest gaps, inventing new maths where Mathlib lacks it. Written and committed
alone before any Lean of SOB1. Information only: adopts nothing, changes no gate word, edits no DRV1 / ELV1 / ELV2 file.
kappa = 1/2, X = 5.41 and L* stay FITTED. Footings never pooled.

## 1. Question

DRV1's A9 table has S2b and S10c-disc OPEN on continuum AQUAL existence (H^1 with Dirichlet traces, Poincare, weak
lower semicontinuity, Rellich; none in Mathlib) and S14b OPEN on G8b's continuum hypotheses H-W, H-R, H-T. SOB1 builds
the minimum on a box Q = prod_i (0, L_i) in R^d (d = n + 1; physics d = 3), with no general Sobolev theory.

## 2. Objects (Lean library SOB1, `fable_independent_2026/lean_2026/SOB1/`)

- Modes: iota = (Fin d -> N), k_i := n_i + 1 >= 1. lambda_k = pi^2 sum_i (k_i / L_i)^2; lambda_min = pi^2 sum_i L_i^-2.
- phi_k(x) = prod_i sqrt(2/L_i) sin(k_i pi x_i / L_i) (smooth on R^d, zero on the faces of Q).
- V := l^2(iota) (Mathlib `lp`), the gradient coordinates a_k = sqrt(lambda_k) c_k. This IS H^1_0(Q) as the closure of
  sine polynomials in the Dirichlet norm (|| grad u ||_{L^2}); no other Sobolev space is used.
- L2Q := L^2(Q) (Mathlib `Lp ℝ 2`), Y := L^2(Q; R^d) (`Lp (EuclideanSpace ℝ (Fin d)) 2`), measure Lebesgue on Q.
- Grad : V -> Y, a |-> sum_k a_k grad(phi_k)/sqrt(lambda_k); U : V -> L2Q, a |-> sum_k (a_k / sqrt(lambda_k)) phi_k.
- The AQUAL functional, c = a0^2/(8 pi G) > 0, a0 > 0, g in Y (external field), rho in L2Q:
  S[a] = integral_Q c f(|Grad a + g| / a0) dx + <rho, U a>,  f(t) = F(t^2) = t^2 - 2t + 2 log(1 + t) (DRV1.LAT.fB).
  Growth: f(t) <= t^2 everywhere and f(t) >= t^2/2 - 2, so S is finite and coercive on V itself; the deep regime's
  cubic small-field growth (f ~ 2t^3/3) needs no W^{1,3}: it is weaker than quadratic. (Checked here before the run;
  if the Lean shows otherwise it is a departure.)

## 3. Proof targets (each a Lean theorem, exact statements in this form)

- T1 `phi_orthonormal`: Orthonormal ℝ (fun k => class of phi_k in L2Q).
- T2 `grad_orthonormal`: Orthonormal ℝ (fun k => class of grad(phi_k)/sqrt(lambda_k) in Y).
- T3 classical link: phi_k vanishes on every face (x_i = 0 or L_i); for each i and x, t |-> phi_k(update x i t) has
  derivative (grad phi_k (x))_i at x_i (the gradient used in T2 is the classical one).
- T4 `Grad` is a linear isometry V -> Y; HasSum (k |-> a_k e_k) (Grad a) and HasSum (k |-> c_k phi_k) (U a): every
  element is the H^1-limit of sine polynomials vanishing on the boundary.
- T5 Poincare: || U a ||^2 <= lambda_min^-1 || Grad a ||^2 for every a in V.
- T6 Rellich: IsCompactOperator U (proved as a norm limit of finite-rank truncations; lambda_k -> infinity).
- T7 existence: there is a in V with S[a] <= S[b] for every b in V (direct method: coercivity, coordinatewise
  compactness, weak lower semicontinuity from the pointwise subgradient). Abstract version for any Hilbert space map
  Grad, any convex Phi with a continuous-linear subgradient everywhere and a quadratic lower bound.
- T8 uniqueness: two minimisers are equal (strict midpoint convexity of v |-> f(|v|), DRV1.LAT.mid_lt; Grad injective).
- T9 weak EL: the minimiser satisfies, for every z in V,
  integral_Q (1/(4 pi G)) mu(|w|/a0) <w, Grad z> dx + <rho, U z> = 0,  w = Grad a + g,  mu(x) = x/(1 + x).
- T10 link to ELV1: if the class of every ELV1 test function eta (IsTestU Q eta) lies in V (as U b = eta, Grad b =
  grad eta), then T9 is ELV1's weak form for that eta. The inclusion C_c^1(Q) subset V is the completeness of the
  Dirichlet sine system; it is proved, or named as the single lemma `test_mem_H10`.
- T11 (stretch) Galerkin: minimisers over the first-N-mode subspaces converge to T7's minimiser (S values converge;
  weak convergence of the coefficients). Optional.

## 4. S14b (G8b's continuum hypotheses; read DRV1/G8bChain.lean and H2N5 RESULT.md)

H-W: W = H^1 of the graded SPHERICAL shell (B4 [1e-2, 1e4] L*, B5 [1, 1e6] L*), regular/Neumann inner face, Dirichlet
outer face, inner product int grad.grad; J : W -> L^2 bounded by Poincare. H-R: A_H^-1 = J T^-1 J*, L^-1 = J J*
(representation / uniqueness of weak solutions). H-T: pointwise H >= K, |Y| <= Ymax < 1 give 0 < delta <= T <= K^-1.
G8b's chain is stated over complex Hilbert spaces.

SOB1 targets the box/Dirichlet/real analogue: B-W (V with Dirichlet inner product, U bounded, ||U|| <= lambda_min^-1/2);
B-T (for a continuous symmetric matrix field Hinv with delta <= Hinv(x) <= K^-1 pointwise, the form
q(a, b) = int <Hinv Grad a, Grad b> is a bounded symmetric operator T on V with delta <= T <= K^-1); B-R (for every
u in L2Q exactly one v in V with q(v, w) = <u, U w> for all w, v = T^-1 U* u); spectral gap: int |grad u|^2 >=
lambda_min ||u||^2.

Words, per hypothesis: DISCHARGED only if SOB1's statement is G8b's statement (same domain, boundary conditions and
scalar field) so that `Cont_chain` can be applied to it; otherwise "NOT DISCHARGED (box analogue PROVED)" or
"NOT DISCHARGED". Predicted before the run: NOT DISCHARGED for all three (shell + Neumann face + ℂ differ from box +
Dirichlet + ℝ).

## 5. Words

- S2b CONTINUUM ON BOXES: **PROVED** if T1-T10 close with `test_mem_H10` proved (existence, uniqueness and the
  distributional EL of the continuum AQUAL minimiser on any box, any g in Y, any rho in L2Q).
  **PARTIAL** with the named residual if T1-T9 close and T10 holds only under `test_mem_H10` (or any T fails; each
  failure named).
  In both cases REGULARITY (the minimiser C^1 / C^2, which ELV1's strong form needs) is NOT part of this word; it is
  reported as the remaining residual of S2b's row. Non-box domains and R^3 are not covered.
- S14b H-W / H-R / H-T: DISCHARGED / NOT DISCHARGED (box analogue PROVED) / NOT DISCHARGED, per section 4.
- SOB1_SPINE_PATCH.md proposes row changes to DRV1 (not applied here). A row moves OPEN only if its OWN residual
  (as written in A9's table) is covered; S10c-disc's A9 residual (consistent variational lattice solver + regrade;
  Gamma-convergence) is not this lane's target except through T11.

## 6. MUTATE (twins; predictions fixed now)

- M-C non-coercive profile (f replaced by 0): the existence theorem's coercivity obligation fails to build (exit 1);
  a witness theorem in the main library proves no minimiser exists for profile 0 and rho != 0 (S unbounded below).
- M-V non-convex profile (a flat-bottomed profile, zero on [0, 1], not strictly convex): the uniqueness theorem's
  strict-midpoint obligation fails to build (exit 1); a witness theorem proves two distinct minimisers (0 and a small
  single sine mode) with g = 0, rho = 0.
- Control: unmutated twin builds (exit 0).

## 7. Hygiene

`lake build SOB1` (lake 4.34 has no -j; LEAN_NUM_THREADS=2), peak RSS under 6 GB; zero sorry; `#print axioms` of every
target = [propext, Classical.choice, Quot.sound]; never import ChainCert; DRV1 / ELV1 / ELV2 files read-only (imported
only); lakefile.toml block appended alone and committed alone; explicit-path commits; push by replay.
