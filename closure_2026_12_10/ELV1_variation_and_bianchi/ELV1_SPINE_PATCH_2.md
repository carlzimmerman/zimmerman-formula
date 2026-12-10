# ELV1 -> DRV1 spine patch 2: S2b from spherical to 3-D on boxes

DRV1 or a later step applies this patch; ELV1 edits no DRV1 file. Source: `RESULT_A1.md`. Lean: library `ELV1`,
modules `Variation3`, `FormB3`, `Spherical3` (namespace `ELV1.D3`). Every theorem depends only on propext,
Classical.choice and Quot.sound (`elv1_a1_axioms.out`). Carl's decision (2026-12-10). Information only; changes no
gate word.

## 1. `SPINE.md` section 1

**Row S2b.** It currently reads PROVED (spherical), from patch 1. Replace the status and Lean columns:

| step | statement | Lean theorem(s) | status | rests on |
|---|---|---|---|---|
| S2b | the field equation is the action's Euler-Lagrange equation | spherical: `ELV1.radial_stationary_iff`, `ELV1.EL_of_stationary`; 3-D: `ELV1.D3.first_variation3`, `ELV1.D3.div_step`, `ELV1.D3.fundamental_lemma3`, `ELV1.D3.stationary3_iff`, `ELV1.D3.formB_stationary3_iff`; link: `ELV1.D3.spherical_consistency` | PROVED (PARTIAL): on any box in R^3, form B's static functional is stationary iff div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho at every interior point (phi C^2, grad phi != 0 on the box, rho continuous); the spherical equation is its radial case. Residual: boxes only (Mathlib's divergence theorem); points with grad phi = 0 not covered. | P1 |

## 2. Gaps list

- (i) S2b: change to "CLOSED in 3-D on boxes away from field nulls (ELV1 A1). Residual: general domains; points
  where grad phi = 0."
- (ii) the non-spherical field equation (G10, G11, G12, G16). The VARIATIONAL part of this gap is closed: the disc
  field equation div(mu grad phi) = 4 pi G rho is now the action's Euler-Lagrange equation in 3-D. What stays open
  is the analysis that solves that equation for a disc (existence, the QUMOND Poisson solve, the phantom density
  off spherical symmetry), which the record does numerically. Suggested wording: "(ii) the non-spherical field
  equation: DERIVED from the action (ELV1 A1, boxes, grad phi != 0); its solution for discs is numerics, NOT
  FORMALIZED."

## 3. `POSTULATES.md`

- **P2 (P-EL).** Status becomes: "THEOREM in spherical symmetry (ELV1) and in 3-D on boxes where grad phi != 0
  (ELV1 A1 `formB_stationary3_iff`). As a postulate, P2 is needed only where grad phi = 0 or outside a box."

## 4. Gates

No gate word changes. G0's row and G10's row may cite `ELV1.D3.formB_stationary3_iff`: the 3-D static field
equation behind the disc numerics comes from the one action by a proved variation.

## 5. Factor convention (for the record)

mu is F', not 2F'. The formula is mu(x) = F'(x^2) = x/(1+x), as in DRV1 S3. The 2 from d|grad phi|^2 turns 8 pi G
into 4 pi G (`ELV1.D3.flux_eq`).
