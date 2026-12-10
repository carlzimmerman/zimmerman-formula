# ELV1 addendum A1 — RESULT: the 3-D variation

Lane ELV1, addendum A1, 2026-12-10. Carl's decision (2026-12-10). Criteria were frozen first
(`FROZEN_CRITERIA_A1.md`, committed alone). Information only; adopts nothing; changes no gate word.
kappa = 1/2 and 5.41 FITTED.

## Verdict, in plain words

**S2b (3-D): PROVED (PARTIAL).** On any box in R^3, Lean now proves that form B's static functional

    S[phi] = integral over the box of [ a0^2/(8 pi G) F(|grad phi|^2/a0^2) + rho phi ] d^3x

is stationary exactly when the AQUAL / QUMOND field equation

    div( mu(|grad phi|/a0) grad phi ) = 4 pi G rho

holds at every interior point. The proof runs through differentiation under the integral sign, Mathlib's
divergence theorem on boxes, and Mathlib's fundamental lemma on open sets, upgraded here from "almost everywhere"
to "everywhere". The generic theorem (any C^1 density L(|grad phi|^2)) holds in every dimension n + 1. For a radial
potential the 3-D equation at x is DRV1's spherical equation d/dr[r^2 mu g] = 4 pi G r^2 rho at r = |x|, so the
spherical S2b is recovered.

**Exact residuals:**
- **(R1) Region.** The region is a box. A general domain would need a divergence theorem Mathlib does not have; it
  has the box version only. For the spine this costs little, because any compactly supported variation of a
  potential on R^3 lives inside some box.
- **(R2) Field nulls.** Form B's instance assumes grad phi != 0 on the closed box, the 3-D analogue of S2b's g > 0.
  At a null of the field, the flux mu(|grad phi|/a0) grad phi was not proved C^1 (it is C^1 there, but the proof
  was not done). So the instance does not cover boxes containing a galaxy's centre or a saddle of the field.
  The generic theorem needs the flux to be C^1 near the box.
- **(R3) Domain of phi.** phi is taken C^2 on all of R^3 rather than only on a neighbourhood of the box. This is a
  stated simplification; only phi's values on the box enter.

**Factor check against DRV1 S2:** mu = F', with mu(x) = F'(x^2) = x/(1+x) as in DRV1 S3; the request's "mu = 2F'"
does not hold in this normalisation. The 2 from d|grad phi|^2 / d grad phi = 2 grad phi turns 8 pi G into 4 pi G.
That gives `flux_eq`: J_i = mu(|grad phi|/a0) d_i phi / (4 pi G). With S = integral [F(|grad phi|^2)/(8 pi G) +
rho phi] the Euler-Lagrange equation is div(F' grad phi) = 4 pi G rho, so mu = F'. "mu = 2F'" holds only if the
equation is written with 8 pi G on the right.

## Per step

| step | statement | word | Lean (`ELV1.D3.`) |
|---|---|---|---|
| A1a | d/dt S[phi + t eta] at 0 = integral over the box of (J . grad eta + rho eta), J = 2 L'(abs(grad phi)^2) grad phi | PROVED (any n + 1) | `first_variation3` (with `pdi_var`, `sq_line`, `continuous_pdi`) |
| A1b | integral of J . grad eta = - integral of eta div J (divergence theorem; faces vanish) | PROVED | `div_step` |
| A1c | fundamental lemma on the open box, pointwise | PROVED (Mathlib a.e. lemma + continuity) | `fundamental_lemma3` |
| A1d | stationary iff div J = rho on the open box | PROVED | `first_variation3_EL`, `stationary3_iff` |
| A1e | form B: stationary iff div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho on the open box (phi C^2, grad phi != 0 on the box) | PROVED | `Fabs_hasDeriv`, `FdB_continuous`, `LB_hasDeriv`, `stationary_lit_iff`, `flux_eq`, `flux_contDiffOn`, `formB_stationary3_iff` |
| A1f | radial phi: div(mu grad phi)(x) = q' + 2q/r, so the 3-D equation at x is DRV1's P-EL at r = abs(x) | PROVED | `Nrm_hasFDeriv`, `pdi_radial`, `gsq_radial`, `div_radial`, `spherical_consistency` |
| S2b (3-D) overall | | **PROVED (PARTIAL: R1 boxes; R2 grad phi != 0; R3 phi on R^3)** | |

A side result: F, extended evenly by F(|s|), is C^1 on R, with derivative s/(sqrt|s| + |s|) (`Fabs_hasDeriv`).
The functional does not change, because |grad psi|^2 >= 0 (`action_lit_eq`).

## Hygiene

| line | result |
|---|---|
| build | `lake build ELV1` exit 0 (`elv1_a1_build.out`): 26.4 s wall, peak RSS 2.87 GB, LEAN_NUM_THREADS=2 (lake 4.34 has no -j). Warnings are style linters and deprecations only. |
| axioms | `elv1_a1_axioms.out`: 36 / 36 A1 theorems give exactly [propext, Classical.choice, Quot.sound]. `elv1_axioms.out` (the 53 earlier lines) was re-run, unchanged. |
| sorry etc. | 0 sorry, 0 admit, 0 native_decide, 0 #eval, 0 axiom in `ELV1.lean`, `ELV1/*.lean`. |
| MUTATE M-c | `elv1_mutate.out`: drop F' (div(grad phi) = rho in place of div J = rho): control exit 0, mutant exit 1, as predicted. M-a and M-b were re-run, still as predicted. |
| DRV1 | No DRV1 file edited. |

## Files

`FROZEN_CRITERIA_A1.md`, `RESULT_A1.md`, `ELV1_SPINE_PATCH_2.md`, `DEPARTURES.md` (D11-D14), `elv1_a1_build.out`,
`elv1_a1_axioms.lean`, `elv1_a1_axioms.out`, `elv1_mutate.py` / `.out`, `elv1_mc_{control,mutant}.lean`.
Lean: `ELV1/Variation3.lean`, `ELV1/FormB3.lean`, `ELV1/Spherical3.lean`, plus the root `ELV1.lean` import.
