# ELV2 → DRV1 spine patch

Lane ELV2 (`RESULT.md`). Applies to `closure_2026_12_10/DRV1_derivation_spine/SPINE.md` and `RESULT.md`. ELV2
theorems are referenced by name from the separate Lean library `ELV2` (`lake build ELV2`), not copied into DRV1.
Information only; adopts nothing; changes no gate word; kappa = 1/2, X = 5.41, L* POSTULATE-FITTED.

## Row S10c-disc

- Lean column, append: `ELV2.JB_strictMono`, `ELV2.weak_unique`, `ELV2.strong_is_weak_on`,
  `ELV2.formB_weak_unique`, `ELV2.formB_strong_unique`, `ELV2.poisson_unique`, `ELV2.stationary_unique`.
- Word stays **PROVED (PARTIAL)**. Residual, new text: "uniqueness PROVED on boxes with Dirichlet data (ELV2): form
  B's flux v -> mu(|v|/a0) v is strictly monotone, so the AQUAL / form B equation, each linear Poisson step of
  QUMOND, and the action's stationary points (ELV1 A1) have at most one C^1 solution with given rho and boundary
  values. Remaining: existence (direct method; Mathlib has no Sobolev spaces), uniqueness on all of R^3 with a
  condition at infinity and on non-box regions, and the identification of K with the L^2 gradient fields of R^3
  (Helmholtz; Mathlib has no Helmholtz-Hodge decomposition of L^2(R^3) and no Newtonian potential)."

## Gap (ii) text

Replace "the residual is 3-D existence / uniqueness for a general disc, the QUMOND Poisson solve and the Helmholtz
identification" with "uniqueness is PROVED on boxes with Dirichlet data (ELV2: strict monotonicity of the flux); the
residual is 3-D existence for a general disc, uniqueness on all of R^3 with a condition at infinity, the QUMOND
Poisson solve and the Helmholtz identification".

## Gate rows G10, G12, G16 (Lean-link column only)

G10's "3-D disc existence / uniqueness (S10c-disc residual)" becomes "3-D disc existence; whole-space uniqueness
(S10c-disc residual; box uniqueness ELV2)". No gate word changes.

## Counts

Unchanged: 34 rows; 28 PROVED, 5 PROVED (PARTIAL), 0 POSTULATE, 1 POSTULATE-FITTED (L*), 0 NOT FORMALIZED.

## Axioms

`elv2_axioms.out`: all 38 ELV2 theorems, the 7 cited ones included, show only propext, Classical.choice,
Quot.sound.
