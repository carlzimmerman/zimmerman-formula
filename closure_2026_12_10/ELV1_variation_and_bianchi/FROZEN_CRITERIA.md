# ELV1 — frozen criteria (written and committed before any Lean)

Lane ELV1, 2026-12-10. Carl's decision (2026-12-10): keep closing the derivation spine. Information only; adopts
nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED.

Target: two steps of DRV1's spine (`closure_2026_12_10/DRV1_derivation_spine/SPINE.md`) that are gaps for formal
reasons only:
- **S2b** (postulate P2, P-EL): the radial field equation d/dr[r^2 mu(g/a0) g] = 4 pi G r^2 rho is assumed to be the
  action's Euler-Lagrange equation.
- **S9** (postulate P8, P-Lambda): rho_Lambda has zero time derivative; the Bianchi / covariant-divergence step is not
  formalized.

Lean: library `ELV1`, modules in `fable_independent_2026/lean_2026/ELV1/`. lakefile: one appended `[[lean_lib]]` block,
committed alone with explicit paths. DRV1's files are read and imported, never edited.

## 1. Scope

### E1 (S2b, generic). First variation, integration by parts, fundamental lemma.
On an interval [a, b] (a < b), for an action S[psi] = integral_a^b ( k(r) L(psi'(r)) + j(r) psi(r) ) dr with
L C^1 on R (L' continuous), k and j continuous on [a, b], phi C^2 on [a, b] (first and second derivatives exist at
every point of [a, b], the second continuous there), and test functions eta C^1 on R with eta(a) = eta(b) = 0:
- E1a: d/dt S[phi + t eta] at t = 0 exists and equals integral (k L'(phi') eta' + j eta) (differentiation under
  the integral, Mathlib's dominated-derivative theorem).
- E1b: if the flux J = k L'(phi') has a derivative J' on [a, b], continuous there, the first variation equals
  integral eta (j - J') (Mathlib's integration by parts; boundary terms vanish).
- E1c: fundamental lemma: a function continuous on [a, b] whose integral against every such eta vanishes is zero on
  [a, b]. Proved here if Mathlib lacks it (test functions: Mathlib's smooth bump functions).
- E1d: phi is stationary (first variation zero for every eta) iff J' = j at every point of [a, b].

### E2 (S2b, form B). The spherical instance.
k(r) = r^2, j(r) = r^2 rho(r), L(p) = a0^2/(8 pi G) F(p^2/a0^2) with DRV1's F (P1), g = phi'.
- E2a: L is C^1 on all of R (including p = 0, where F's sqrt is not differentiable in s), L'(p) =
  p |p| / (4 pi G (a0 + |p|)), which equals DRV1's flux mu(p/a0) p / (4 pi G) for p > 0.
- E2b: for 0 < a < b, phi C^2 on [a, b] with phi' > 0 there, rho continuous on [a, b]: phi is stationary iff
  DRV1's P-EL statement (`HasDerivAt (fun s => s^2 * (muB (g s / a0) * g s)) (G * (4 pi r^2 rho r)) r`) holds at
  every r in [a, b].
- E2c (wiring): stationarity on every [a, b] in (0, inf), with P-matter and P-regularity, gives DRV1's law
  g = nu(g_N/a0) g_N at every r > 0 through DRV1's own `spherical_law`, and builds a `DRV1.StaticSphere` with P2
  replaced by stationarity.
- Not claimed: the non-spherical 3-D variation (S2b for discs). If it is not proved, the word is PROVED (spherical)
  and the 3-D case is named as the residual.

### E3 (S9). FRW reduction of the covariant conservation law.
Coordinates x^0 = t, x^i; flat FRW metric g = diag(-1, a^2, a^2, a^2), a > 0, a differentiable. Partial derivatives
are defined as one-variable derivatives along a coordinate line, so homogeneity is proved, not assumed.
- E3a: the inverse metric; the Christoffel symbols computed from the metric by the Levi-Civita formula:
  Gamma^0_ij = a a' delta_ij, Gamma^i_0j = Gamma^i_j0 = (a'/a) delta^i_j, all others zero.
- E3b: for the perfect fluid T^{mu nu} = (rho + p) u^mu u^nu + p g^{mu nu}, u = (1, 0, 0, 0) (unit, proved), the
  covariant divergence nabla_mu T^{mu nu} has nu = 0 component rho' + 3 (a'/a)(rho + p) and spatial components 0.
  Hence nabla_mu T^{mu nu} = 0 iff rho' + 3H(rho + p) = 0. The continuity equation is a conclusion, never a premise.
- E3c: p = -rho and nabla T = 0 give rho constant; with DRV1's S8 tie (`Scale.a0tie`), a0 = kappa c sqrt(G rho_Lambda)
  is constant (through DRV1's `a0_const`).
- E3d (converse): p = w rho with w != -1, H != 0 and rho != 0 at some time give rho not constant, and a0 not constant
  (kappa, c, G > 0, rho > 0).
- Stretch, scored only if proved: the contracted Bianchi identity nabla_mu G^{mu nu} = 0 for the Einstein tensor of the
  flat FRW metric (a C^2), computed from the Christoffel symbols. If not proved, the general and the FRW Einstein-tensor
  Bianchi identity are NOT claimed; E3 is then the reduction of covariant conservation only.
- Not claimed: the Bianchi identity on a general spacetime. The physics premise that the Lambda component is
  separately conserved (couples to no field) stays a premise and is named.

## 2. Words per step
PROVED / PROVED (PARTIAL: exact residual) / NOT PROVED (exact Mathlib gap). Each word names its Lean theorems.

## 3. Hygiene (each a pass/fail line in RESULT.md)
- H1 `lake build ELV1` passes; LEAN_NUM_THREADS=2 (lake 4.34 has no -j); peak RSS under 6 GB (measured).
- H2 `#print axioms` on every exported theorem: only propext, Classical.choice, Quot.sound.
- H3 no `sorry`, no `native_decide`, no float `#eval`, no physics `axiom`.
- H4 MUTATE twins, prediction written here first:
  - M-a: the field equation with the r^2 dropped (d/dr[mu(g/a0) g] = 4 pi G r^2 rho) is NOT the Euler-Lagrange
    equation: a library theorem exhibits a stationary field that violates it, and a mutant file stating E2b with the
    dropped r^2 fails to compile (exit != 0).
  - M-b: p = -rho/2 does NOT give constant rho: a library theorem exhibits a conserved FRW solution
    (a = e^t, rho = e^{-3t/2}) with rho(1) != rho(0), and a mutant file claiming constancy for p = -rho/2 fails to
    compile (exit != 0).
  - Control: the unmutated files compile (exit 0).
- H5 DRV1 files untouched (git diff of DRV1/ by this lane empty).

## 4. Deliverables
FROZEN_CRITERIA.md (this file, committed alone), RESULT.md (verdict first, plain words), DEPARTURES.md,
ELV1_SPINE_PATCH.md (SPINE.md rows that change, with theorem names; applied by DRV1 or a later step, not here),
build / axiom / mutate logs.
