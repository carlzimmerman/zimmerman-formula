# ELV2 — frozen criteria: uniqueness of the 3-D field equation (written and committed before any Lean)

Lane ELV2, 2026-12-10. Carl's decision (2026-12-10): keep working on the mathematical spine. Information only;
adopts nothing; changes no gate word. kappa = 1/2, X = 5.41 and L* stay POSTULATE-FITTED. Footings are never pooled.
Cold dark energy is a gravitating field component.

Target: DRV1 `SPINE.md` gap (ii), row S10c-disc, whose residual reads "3-D existence / uniqueness for a general disc
and the Helmholtz identification".

## 0. Scope split with ELV1 addendum A1 (stated before any Lean)

The 3-D Euler-Lagrange variation (target (A) of this lane's brief) is already frozen by ELV1 addendum A1
(`ELV1_variation_and_bianchi/FROZEN_CRITERIA_A1.md`: first variation, divergence step, fundamental lemma and
stationary iff div(mu(|grad phi|/a0) grad phi) = 4 pi G rho on boxes in R^(n+1)), and its Lean is being written in
another session. ELV2 does not duplicate it. (A) is scored here as **NOT CLAIMED BY ELV2 (owned by ELV1 A1)**. ELV2
imports nothing from ELV1, so the two lanes cannot break each other's builds. ELV2 imports DRV1 (for `DRV1.muB`) and
Mathlib only.

## 1. Setting

R^(n+1) = `Fin (n + 1) → ℝ`. Box U = Icc a b (a <= b), open box O = product of the open intervals, boundary
dU = U \ O. Partial derivative d_i f x = fderiv f x (e_i); gradient grad f x = (d_i f x)_i; dot product
u . v = sum_i u_i v_i; |v| = sqrt(v . v). A flux map is J : R^(n+1) -> R^(n+1). Form B's flux (DRV1 S2a, S3, per
4 pi G): J_B(v) = mu(|v|/a0) v with mu = DRV1's `muB`, mu(x) = x/(1 + x), a0 > 0.

## 2. Targets

### B1 (algebra). Strict monotonicity of form B's flux.
- B1a: for every a0 > 0 and all u != v in R^(n+1): (J_B(u) - J_B(v)) . (u - v) > 0. (Proof route: J_B(v) =
  m(|v|) v with m(t) = t/(a0 + t) >= 0 and t m(t) = t^2/(a0 + t) strictly increasing on t >= 0; Cauchy-Schwarz.)
- B1b: J_B is continuous.
- Word: PROVED / NOT PROVED.

### B2 (weak uniqueness, Dirichlet, on a box).
Weak solution: phi C^1 on R^(n+1) with, for every test eta in the Dirichlet class (eta C^1 on R^(n+1), eta = 0 on dU),
integral over U of J(grad phi) . grad eta = - integral over U of sigma eta.
- B2: for any continuous, strictly monotone J, two weak solutions phi1, phi2 with the same source sigma and the same
  boundary values (phi1 = phi2 on dU) agree on all of U. (The monotone-operator argument: test with
  psi = phi1 - phi2; the integrand (J(grad phi1) - J(grad phi2)) . grad psi is continuous and >= 0 with zero
  integral, so it vanishes on O; strict monotonicity gives grad psi = 0 on O; the mean value theorem along a segment
  from the corner a gives psi = psi(a) = 0.)
- Word: PROVED / NOT PROVED.

### B3 (strong solutions are weak solutions, Dirichlet class).
- B3: if V = J(grad phi) is C^1 on R^(n+1) and div V = sigma at every point of O, then phi is a weak solution for
  every Dirichlet test eta (Mathlib's divergence theorem on boxes applied to eta V; face terms vanish because eta = 0
  on dU). The test class here is larger than A1's compact-support class.
- B3': corollary (strong uniqueness): two such strong solutions with equal boundary values agree on U.
- Word: PROVED / NOT PROVED.

### B4 (form B instance).
- B4: for a0 > 0, two C^1 potentials phi1, phi2 whose form-B fluxes mu(|grad phi_k|/a0) grad phi_k are C^1, which
  satisfy div(mu(|grad phi_k|/a0) grad phi_k) = 4 pi G rho on O and agree on dU, agree on U. Also the weak version.
- B overall word: **PROVED** if B1-B4 compile; **PROVED (PARTIAL)** with residual named if only part lands. In
  either case the following residuals are named in advance and NOT claimed:
  - R-B1 whole-space uniqueness with a condition at infinity (grad psi -> 0 / finite-energy class on R^3): needs
    approximation of psi by compactly supported test functions with control of the tail flux (cut-off argument)
    or a Sobolev / Beppo Levi space D^{1,2}(R^3). Mathlib has no Sobolev spaces; the cut-off argument is
    formalizable in principle but not attempted.
  - R-B2 regions other than boxes.
  - R-B3 weak solutions below C^1 (W^{1,p} potentials): no Sobolev spaces in Mathlib.

### C (named residuals; NOT CLAIMED, NOT FORMALIZED by this lane)
- R-C1 existence (direct method): S[phi] convex and coercive on D^{1,2}(R^3) (or W^{1,2}_0(U)), weakly lower
  semicontinuous, minimiser exists, minimiser is a weak solution. Mathlib gap: Sobolev spaces, Rellich/weak
  compactness on them, regularity (C^{1,alpha}) of the minimiser.
- R-C2 Helmholtz identification: AQUAL mu(|grad phi|/a0) grad phi = grad phi_N + curl A versus QUMOND
  grad phi = nu(|grad phi_N|/a0) grad phi_N + curl A'; the curl terms vanish in spherical, slab and cylinder symmetry
  (DRV1 S2c, S10c-disc (a), (b)) but not in general. Mathlib gap: Helmholtz-Hodge decomposition of L^2(R^3) vector
  fields, Newtonian potential on R^3.
- Word for C: NOT FORMALIZED (residuals named).

## 3. Hygiene (each a pass/fail line in RESULT.md)
- H1 `lake build ELV2` passes with LEAN_NUM_THREADS=2, peak RSS measured; run only when no other Lean build is live.
- H2 `#print axioms` on every exported theorem: only propext, Classical.choice, Quot.sound.
- H3 no sorry, no admit, no native_decide, no #eval, no axiom.
- H4 MUTATE twins (prediction: every control exits 0, every mutant exits != 0):
  - M1 (non-monotone flux): B1a stated for m(t) = 1/(1 + t^2) in place of form B's m (J(v) = v/(1 + |v|^2), whose
    t m(t) = t/(1 + t^2) is not monotone) fails to compile; the library also proves it false (u = e_0/2,
    v = 2 e_0 give J(u) = J(v), u != v).
  - M2 (boundary condition dropped): B3' / B4 with the hypothesis phi1 = phi2 on dU removed fails to compile; the
    library also proves the mutant claim false (rho = 0, phi1 = 0, phi2 = x_0: both form-B strong solutions,
    phi2 != phi1 inside the unit box).
  - M3 (monotonicity dropped): B2 with the strict-monotonicity hypothesis removed fails to compile (no library
    counter-proof promised).
  - Controls: the unmutated statements with their library proofs compile.
- H5 no DRV1 or ELV1 file edited; the lakefile change is one appended `[[lean_lib]] name = "ELV2"` block, committed
  alone with explicit paths.

## 4. Deliverables
FROZEN_CRITERIA.md (this file, committed alone), RESULT.md (verdict first), DEPARTURES.md, ELV2_SPINE_PATCH.md
(S10c-disc residual narrowed; gap (ii) text), applied to DRV1's SPINE.md / RESULT.md as 8f22db1f4d applied ELV1's;
build / axiom / mutate logs. Lean: `fable_independent_2026/lean_2026/ELV2.lean`, `ELV2/*.lean`.
Spine counts are predicted unchanged by B (S10c-disc stays PROVED (PARTIAL) with a narrower residual) unless the
DRV1 row is split; any change is reported in RESULT.md.
