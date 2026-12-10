# ELV1 addendum A2 — frozen criteria: field nulls and general domains (written and committed before any A2 Lean)

Lane ELV1, addendum A2, 2026-12-10. Carl's decision (2026-12-10): close the two residuals left by addendum A1
(S2b 3-D PROVED (PARTIAL: boxes; grad phi != 0)). Information only; adopts nothing; changes no gate word.
kappa = 1/2 and 5.41 FITTED.

## 1. Residual N: field nulls (points where grad phi = 0)

Diagnosis to be checked in Lean: A1's obstruction is not the action. The extended density Lambda(s) =
a0^2/(8 pi G) F(|s|/a0^2) is already C^1 on R (A1), so the first variation holds across nulls. The obstruction is
the regularity of the flux J = Lambda'(|grad phi|^2) grad phi, because Lambda'(s) ~ sqrt(s) is not differentiable
at s = 0 (this is form B's deep limit, mu(x) ~ x, i.e. nu ~ y^(-1/2)). As a function of v = grad phi, however,
J(v) = mu(|v|/a0) v / (4 pi G) = |v| v / ((a0 + |v|) 4 pi G) is O(|v|^2) at v = 0.

Statements, in order of strength; the strongest one proved is the word:
- N1 (weak form, no regularity beyond C^1): for phi C^1 on R^(n+1), phi is stationary on the box iff
  integral of (J . grad eta + rho eta) = 0 for every test eta, with J = mu(|grad phi|/a0) grad phi / (4 pi G) at
  every point, nulls included.
- N2 (the flux is C^1 everywhere): v -> mu(|v|/a0) v is C^1 on Euclidean R^(n+1), with derivative 0 at v = 0. Hence
  for phi C^2 the flux of A1 is C^1 on all of R^(n+1).
- N3 (strong form across nulls, pointwise): for phi C^2 and rho continuous on the box, phi is stationary iff
  div( mu(|grad phi|/a0) grad phi ) = 4 pi G rho at EVERY point of the open box. The hypothesis grad phi != 0 of A1e
  is removed; no measure-zero assumption on the null set is made.
- N4 (consequence at nulls): if phi is C^2 and stationary and grad phi(x) = 0 at an interior point x, then
  rho(x) = 0. A C^2 solution has no field null inside matter. Where rho(x) > 0 at a null (the centre of a cored
  galaxy), the solution is not C^2; there only N1 (weak form) applies. This is stated as a regularity fact; no claim
  is made about which C^1 solutions exist.

Options named in the request that are not needed if N3 is proved: a regularised F_eps with an EL limit; a proof
that nulls form a closed set of measure zero. If N3 fails, N1 plus whichever of these is reached is reported.

## 2. Residual D: general domains

Region: any bounded open set U in R^(n+1). Functional: S_U[phi] = integral over U of [ Lambda(|grad phi|^2) + rho phi ].
Variations: eta C^1 with compact support, tsupport eta inside U.

- D1 (first variation on U): phi C^1, Lambda C^1, rho continuous on closure U: d/dt S_U[phi + t eta] at 0 =
  integral over U of (J . grad eta + rho eta). Boundedness gives a compact closure for the domination bound.
- D2 (integration by parts on U): J C^1 on an open set containing U: integral over U of J . grad eta =
  - integral over U of eta div J. Proved with Mathlib's whole-space integration by parts for compactly supported
  functions (`integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable`), one coordinate at a time; no partition of unity
  and no boundary regularity are needed because eta vanishes near the boundary of U.
- D3 (fundamental lemma on any open U): continuous on U, zero integral against every test, then zero on U.
- D4: phi stationary on U iff div J = rho at every point of U.
- D5 (form B on U, with N): for phi C^2 and rho continuous on closure U, phi is stationary for form B's functional
  on U iff div( mu(|grad phi|/a0) grad phi ) = 4 pi G rho at every point of U, nulls included.

Residuals named in advance (they stay unless proved): phi is assumed C^2 on all of R^(n+1) (not only near U);
unbounded U (whole space with a condition at infinity) is not covered; existence of solutions is not addressed.

## 3. Words
Per residual: PROVED / PROVED (PARTIAL: exact residual) / NOT PROVED (exact Mathlib gap). N is scored on N3 (N1 and
N4 reported beside); D on D5.

## 4. Hygiene
- `lake build ELV1` passes with LEAN_NUM_THREADS=2 (lake 4.34 has no -j). Peak RSS is measured.
- `#print axioms` on every A2 theorem gives only propext, Classical.choice, Quot.sound.
- No sorry, no native_decide, no float #eval.
- MUTATE M-d (nulls): the N2 statement "derivative 0 at v = 0" with the Newtonian flux v -> v (mu = 1) in place of
  form B's, same proof: predicted to fail to compile. Its control (form B's flux) is predicted to compile.
- MUTATE M-e (domains): D2 with the hypothesis tsupport eta inside U dropped, same proof: predicted to fail to
  compile. Its control is predicted to compile.
- No DRV1 file is edited. A2 Lean goes in new ELV1 modules plus the `ELV1.lean` root import.

## 5. Deliverables
RESULT_A2.md (verdict first, per residual), ELV1_SPINE_PATCH_3.md for DRV1, departures appended to DEPARTURES.md,
logs.
