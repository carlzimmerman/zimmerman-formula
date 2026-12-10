# ELV1 -> DRV1 spine patch 3: S2b across field nulls and on any bounded open set

DRV1 or a later step applies this patch; ELV1 edits no DRV1 file. Source: `RESULT_A2.md`. Lean: library `ELV1`,
modules `Nulls3` and `Domain3` (namespace `ELV1.D3`), on top of patch 2's `Variation3`, `FormB3` and `Spherical3`.
Every A2 theorem depends only on propext, Classical.choice and Quot.sound (`elv1_a2_axioms.out`). Carl's decision
(2026-12-10). Information only; changes no gate word.

## 1. `SPINE.md` section 1

**Row S2b.** It currently reads PROVED (PARTIAL: boxes; grad phi != 0), from patch 2. Replace the status and Lean
columns:

| step | statement | Lean theorem(s) | status | rests on |
|---|---|---|---|---|
| S2b | the field equation is the action's Euler-Lagrange equation | spherical: `ELV1.radial_stationary_iff`, `ELV1.EL_of_stationary`; 3-D: `ELV1.D3.stationaryU_iff`, `ELV1.D3.formB_stationaryU_iff` (any bounded open U), `ELV1.D3.formB_stationary3_iff_all` (box), `ELV1.D3.formB_weakU_iff` (weak form); nulls: `ELV1.D3.Jv_contDiff`, `ELV1.D3.null_forces_vacuumU`; link: `ELV1.D3.spherical_consistency` | PROVED (PARTIAL): on any bounded open U in R^3, form B's static functional is stationary iff div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho at every point of U, field nulls included (phi C^2 on R^3, rho continuous on closure U). For phi only C^1 (e.g. a cored galaxy centre) the weak form holds. A C^2 solution has no field null where rho > 0. The spherical equation is the radial case. Residual: phi C^2 on all of R^3; bounded U only; existence not addressed. | P1 |

## 2. Gaps list

- (i) S2b: change to "CLOSED in 3-D on any bounded open set, field nulls included (ELV1 A1 + A2). Residual: phi
  assumed C^2 on R^3 (C^1 for the weak form); unbounded domains; existence."
- (ii) the non-spherical field equation: the variational part stays closed (patch 2), now without the box and
  grad phi != 0 provisos. Suggested wording: "(ii) the non-spherical field equation: DERIVED from the action (ELV1
  A1/A2, any bounded open region, nulls included); its solution for discs is numerics, NOT FORMALIZED."

## 3. `POSTULATES.md`

- **P2 (P-EL).** Status becomes: "THEOREM in spherical symmetry (ELV1) and in 3-D on any bounded open region,
  field nulls included (ELV1 A2 `formB_stationaryU_iff`; weak form `formB_weakU_iff` for C^1 potentials). Not needed
  as a postulate on any bounded region; it would be needed only for the whole space with a condition at infinity."

## 4. Gates

No gate word changes. G0's and G10's rows may cite `ELV1.D3.formB_stationaryU_iff` in place of
`formB_stationary3_iff`.

## 5. One fact worth recording beside S3 (deep limit)

`null_forces_vacuumU`: form B's flux has derivative 0 at a field null (deep limit, mu(x) ~ x). So a C^2 potential
has no field null inside matter, and a galaxy centre with rho > 0 has a potential that is C^1 but not C^2. There
the field equation holds in the weak form (`formB_weakU_iff`). This is a regularity statement about form B, not a
prediction, and it changes no gate.
