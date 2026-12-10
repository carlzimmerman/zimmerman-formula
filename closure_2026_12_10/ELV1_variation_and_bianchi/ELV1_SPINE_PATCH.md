# ELV1 -> DRV1 spine patch (to be applied by DRV1 or a later step; ELV1 edits no DRV1 file)

Source: lane ELV1, `closure_2026_12_10/ELV1_variation_and_bianchi/RESULT.md`. Lean library `ELV1`
(`lake build ELV1`), which imports DRV1's `Law`, `Field`, `Scale` and `Spine` unchanged. Every theorem below depends
only on propext, Classical.choice and Quot.sound (`elv1_axioms.out`). Carl's decision (2026-12-10). Information only;
changes no gate word.

## 1. `SPINE.md` section 1, rows that change

**Row S2b.** Replace the status and Lean columns.

| step | statement | Lean theorem(s) | status | rests on |
|---|---|---|---|---|
| S2b | the field equation d/dr[r^2 mu g] = 4 pi G r^2 rho is the action's Euler-Lagrange equation | `ELV1.first_variation`, `ELV1.first_variation_EL`, `ELV1.fundamental_lemma`, `ELV1.stationary_iff_EL`, `ELV1.Lrad_hasDeriv`, `ELV1.radial_stationary_iff`, `ELV1.EL_of_stationary` | PROVED (spherical): form B's radial action is stationary on [a, b] iff DRV1's P-EL holds on [a, b] (phi C^2, phi' > 0, rho continuous). The non-spherical 3-D variation is NOT FORMALIZED (see gap (ii)). | P1 |

**Row S4.** Add to the Lean column: `ELV1.law_of_stationary` (the law from stationarity, P-matter and P-regularity,
with no P-EL premise). Add to the status: "P2 not needed in spherical symmetry
(`ELV1.staticSphereOfStationary` builds a `StaticSphere` whose `EL` field is proved)".

**Row S9.** Replace the status and Lean columns.

| step | statement | Lean theorem(s) | status | rests on |
|---|---|---|---|---|
| S9 | a0 constant (AZT1) | `Scale.rho_const_of_bianchi`, `Scale.a0_const`; on flat FRW: `ELV1.FRW.christoffel`, `ELV1.FRW.conservation_iff`, `ELV1.FRW.lambda_rho_const`, `ELV1.FRW.lambda_a0_const`; Bianchi: `ELV1.FRW.ricci`, `ELV1.FRW.einstein`, `ELV1.FRW.bianchi_frw`, `ELV1.FRW.conservation_of_einstein`, `ELV1.FRW.lambda_const_of_einstein`, `ELV1.FRW.a0_const_of_einstein`; converse: `ELV1.FRW.rho_varies`, `ELV1.FRW.a0_varies` | PROVED (flat FRW): Christoffel symbols from the metric; nabla_mu T^{mu nu} = 0 iff rho' + 3H(rho + p) = 0; nabla_mu G^{mu nu} = 0 (contracted Bianchi on FRW); p = -rho gives rho_Lambda and a0 constant; w != -1 gives both varying. The Bianchi identity on a general spacetime is NOT CLAIMED. | P8' (below) |

## 2. `SPINE.md`, "Gaps that keep the spine PARTIAL"

- (i) S2b: change to "CLOSED in spherical symmetry (ELV1). The 3-D variation belongs with (ii)."
- (iii) S9: change to "CLOSED on flat FRW (ELV1): the Christoffel symbols, the covariant divergence and the
  contracted Bianchi identity are all computed from the metric. The general-spacetime identity is not claimed."
- The closing sentence "(i), (iii) and the literature formulas in P12 and P13 are standard results that Mathlib
  cannot yet state" becomes: "(i) and (iii) are proved in their spherical / FRW scope (ELV1). The literature formulas
  in P12 and P13 remain."

Step count, if DRV1's other rows are unchanged when this patch is applied: S2b moves from POSTULATE to PROVED, so
29 of 33 PROVED, 0 POSTULATE, 1 POSTULATE-FITTED (L*), 3 NOT FORMALIZED. S9 was already counted PROVED (from P8). It
stays PROVED, with P8 now discharged on FRW. DRV1 is formalizing other rows concurrently, so recount when applying.

## 3. `POSTULATES.md` rows that change

- **P2 (P-EL).** Status becomes: "THEOREM in spherical symmetry (ELV1 `radial_stationary_iff`, `EL_of_stationary`).
  The dynamics is stationarity of the radial action built from P1. As a postulate, P2 is needed only for
  non-spherical systems."
- **P8 (P-Lambda).** Status becomes: "THEOREM on flat FRW from P8'. P8' says the Lambda component exchanges no energy
  with the other sectors: either it is conserved on its own (`ELV1.FRW.lambda_rho_const`), or Einstein's equation
  holds for the total fluid and the non-Lambda sector is conserved on its own
  (`ELV1.FRW.lambda_const_of_einstein`). The covariant-divergence calculus is now formalized on FRW."

## 4. `SPINE.md` section 2 (gates)

No gate word changes. G0's row may add `ELV1.radial_stationary_iff` beside `flux_from_F` and `spherical_law` under
"the static law comes from one action", because the static spherical law now follows from the action by a proved
variation.
