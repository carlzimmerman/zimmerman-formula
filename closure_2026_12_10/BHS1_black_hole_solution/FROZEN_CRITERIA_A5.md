# BHS1 addendum A5 — the full 4-D field equations of (A) on the Painleve-Gullstrand SdS chart, in Lean (frozen criteria)

Committed ALONE, before any A5 script, Lean module or number. Carl's decision (2026-12-10): open addendum A5 to BHS1
(chain closure for DRV1 row S18; the answer is what Lean certifies). Information only: adopts nothing, changes no gate
word, edits no DRV1 file (an S18 patch is written instead). kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings
never pooled. Cold dark energy is a gravitating field component.

## 1. Target

DRV1 A15 left S18 OPEN: A4's premise `PalaisStaticSpherical` bundles Palais symmetric criticality with two
sympy-only steps (restriction of (A) to the ansatz, the total-derivative drop). A5 bypasses the reduction: it
evaluates the FULL covariant field equations of (A) on the explicit Painleve-Gullstrand SdS chart, with no symmetry
reduction and no reduced Lagrangian.

- Chart (T, r, theta, phi), metric ds^2 = -(1 - v^2) dT^2 + 2 v dT dr + dr^2 + r^2 dOmega^2, v = s sqrt(2M/r + Lambda
  r^2/3), s = +-1 (both clock orientations); clock T (the coordinate); P = 0; multiplier lambda = 0.
- Domain: r > 0, 0 < f(r) < 1 (f = 1 - v^2), sin theta != 0. Every gamma_L (every L*), Lambda, M, mu_K, K != 0, every
  W, F with W(0) = W'(0) = F(0) = 0 (F'(0) arbitrary where it drops out; reported).

## 2. What Lean proves (first principles on one chart)

- Metric components as explicit real functions of x : Fin 4 -> R; the inverse metric written explicitly and proved to
  be the inverse.
- Partial derivatives are Mathlib `deriv` along coordinate lines (Function.update). Christoffel symbols, Ricci tensor
  (d_a Gam^a_bc - d_c Gam^a_ba + Gam Gam - Gam Gam), Ricci scalar and G_mn + Lambda g_mn are built from these, for a
  general C^2 function v on an open set; then specialised to SdS.
- Clock sector: Q = sqrt(-g^{ab} d_aT d_bT) = 1 identically; n_a = -d_aT/Q; acceleration A_m = n^a nabla_a n_m = 0
  (free fall); the khronon current and its divergence vanish.
- The covariant equations of (A) on configurations with P = 0, lambda = 0, written out (metric, clock, P, lambda) with
  their mu_K, W(0), gamma_L F(0), F'(0) terms kept, all vanish at every point of the domain, componentwise.

## 3. The remaining premise (named, expected)

`CovariantELForm`: the Euler-Lagrange equations of (A) on configurations with P = 0 and lambda = 0 are the ones written
in Lean. Its content:
- Hilbert's variation: delta int sqrt(-g) (R - 2 Lambda) = int sqrt(-g) (G_mn + Lambda g_mn) delta g^mn (a literature
  theorem; Lean has no variational calculus on manifolds);
- the algebraic variations of the mu_K term in g^mn and d_m T (derived here by sympy as exact partial derivatives);
- the P sector at P = 0: Pi and every P-term of the density are linear in the P jets, so their metric and clock
  variations vanish at P = 0 except the -(W(0) + gamma_L F(0)) g_mn/2 cosmological piece, and the P equation is
  A_m + lambda n_m - gamma_L (d_m F'(Pi) + F'(Pi) A_m) - K W'(0) e_m = 0 (sympy linearity check on a generic jet).
Lean also proves the elementary fact behind the mu_K part: a density (Q-1)^2 times anything differentiable has zero first
derivative along every direction at Q = 1.

## 4. Checks and controls

- **K0 (term by term):** sympy computes Gamma, Ricci, R and G + Lambda g for the same chart with general v(r); the Lean
  closed forms (Gamma table, Ricci table, Einstein table) are printed next to sympy's and differenced (must be 0). Sympy
  derives the mu_K stress and current from the action by exact differentiation in symbolic g^mn and d_m T and prints
  them next to the Lean expressions.
- **MUTATE:** Lean twin `BHS1_A5_MUTATE.lean`: (M-a) F(0) = 3/7 must not give the metric equation; (M-b) a wrong f
  (Lambda r^2/2 in v) must not give G + Lambda g = 0. Both must fail to compile (exit 1).
- Standard axioms only, zero sorry; peak RSS <= 6 GB (split per component if needed). lakefile.toml re-read before any
  edit (expected: none; BHS1 lib exists).

## 5. Words

- **S18 PROVED** (no named premise) / **PROVED MODULO CovariantELForm** (or another named premise) / **NOT DONE**.
- Expected: PROVED MODULO CovariantELForm, with Palais, the ansatz restriction and the total-derivative drop GONE from
  the premise; the remaining premise is Hilbert's variation plus algebraic matter variations.

## 6. By-hand guess (before any code)

PG SdS is vacuum + Lambda with a geodesic unit clock, so G + Lambda g = 0, Q = 1, A = 0 should go through; every
matter term is O((Q-1)^2) or O(P) at the background. Main risk: Lean cost of the Ricci expansion.
