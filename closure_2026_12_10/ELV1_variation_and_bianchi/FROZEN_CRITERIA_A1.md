# ELV1 addendum A1 — frozen criteria: the 3-D variation (written and committed before any A1 Lean)

Lane ELV1, addendum A1, 2026-12-10. Carl's decision (2026-12-10): close the 3-D variation, the spine's main
remaining gap after the ELV1 patch (applied by DRV1). Information only; adopts nothing; changes no gate word.
kappa = 1/2 and 5.41 FITTED.

## 1. Scope

Region: a closed box U = [a, b] in R^(n+1) = Fin (n+1) -> R (a <= b), interior O = product of the open intervals.
This is the region where Mathlib's divergence theorem (`integral_divergence_of_hasFDerivAt_off_countable'`)
applies. Partial derivatives are d_i f(x) = fderiv f x (e_i); |grad phi|^2 = sum_i (d_i phi)^2; the divergence of a
vector field V is sum_i fderiv (V_i) x (e_i).

Functional: S[phi] = integral over U of [ Lambda(|grad phi|^2) + rho phi ] d^(n+1)x. Form B takes
Lambda(s) = a0^2 / (8 pi G) F(s / a0^2) with DRV1's F (P1), which is DRV1's radial density written in s = |grad phi|^2.

Variations: eta C^1 on R^(n+1) with compact support, tsupport eta inside O.

- A1a (first variation): for phi C^1, Lambda C^1 on R and rho continuous on U, d/dt S[phi + t eta] at t = 0 exists and
  equals integral over U of ( J . grad eta + rho eta ), with J_i = 2 Lambda'(|grad phi|^2) d_i phi.
- A1b (divergence step): if J is C^1 on an open set containing U, the first variation equals
  integral over U of eta ( rho - div J ). Proved with Mathlib's divergence theorem; the face terms vanish because eta
  vanishes off O.
- A1c (fundamental lemma on the open box): a function continuous on O whose integral against every such eta is zero
  vanishes at every point of O. Mathlib's `IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero` may be used, with the
  upgrade from almost everywhere to everywhere proved by continuity.
- A1d: phi is stationary iff div J = rho at every point of O.
- A1e (form B): Lambda is extended to s < 0 by Lambda(|s|), which leaves S unchanged because |grad psi|^2 >= 0. Under
  that extension Lambda is C^1 on R, and J = mu(|grad phi|/a0) grad phi / (4 pi G) wherever grad phi != 0, with
  mu(x) = F'(x^2) = x/(1+x) as in DRV1 S3. Hence: for phi C^2 with grad phi != 0 on U, phi is stationary iff
  div( mu(|grad phi|/a0) grad phi ) = 4 pi G rho on O. This is the AQUAL / QUMOND field equation.
  Factor check against DRV1 S2: mu = F' evaluated at |grad phi|^2/a0^2; the 2 from d|grad phi|^2 / d(grad phi)
  turns 8 pi G into 4 pi G.
- A1f (spherical consistency, n + 1 = 3): for a radial phi = Phi(|x|) with Phi' = g > 0, at x != 0,
  div( mu grad phi )(x) = (1/r^2) d/dr[ r^2 mu(g/a0) g ] at r = |x|. So the 3-D equation at x is DRV1's / ELV1's
  spherical S2b equation at r = |x|.

Residuals named in advance, scored as PROVED (PARTIAL) if they stay:
- regions other than boxes (general domains with boundary);
- points where grad phi = 0. Form B's flux is not proved C^1 there, so A1e assumes grad phi != 0 on U, the 3-D
  analogue of S2b's g > 0.

## 2. Words
PROVED / PROVED (PARTIAL: exact residual) / NOT PROVED (exact Mathlib gap), per step and for S2b (3-D).

## 3. Hygiene
- `lake build ELV1` passes with LEAN_NUM_THREADS=2 (lake 4.34 has no -j). Peak RSS is measured.
- `#print axioms` on every A1 theorem gives only propext, Classical.choice, Quot.sound.
- No sorry, no native_decide, no float #eval.
- MUTATE M-c (drop F'): the A1d statement with div(grad phi) in place of div J (the flux without Lambda') is
  predicted to fail to compile. The unmutated control is predicted to compile.
- No DRV1 file is edited. The A1 Lean goes in new ELV1 modules plus the `ELV1.lean` root import.

## 4. Deliverables
RESULT_A1.md (verdict first), ELV1_SPINE_PATCH_2.md (S2b: spherical -> 3-D on boxes), departures appended to
DEPARTURES.md as D11 onward, logs.
