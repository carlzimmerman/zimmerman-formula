# ELV1 -> DRV1 spine patch 5: S14b on R^3, Morawetz integration and the galaxy weighted Hardy

DRV1 or a later step applies this patch; ELV1 edits no DRV1 file. Source: `RESULT_A4.md`. Lean: library `ELV1`,
modules `Slice5`, `Smooth5`, `Integrate5`, `IdentityG5`, `Galaxy5`, `NoGo5` (namespace `ELV1.D3`). Every A4 theorem
depends only on propext, Classical.choice and Quot.sound (`elv1_a4_axioms.out`). Carl's decision (2026-12-11).
Information only; changes no gate word. Applies on top of patch 4.

## 1. `SPINE.md` section 1, row S14b

In the R^3 clause written by patch 4, replace the Morawetz bullet and the OPEN bullet with:

> - Morawetz (Minkowski, Neon's f = r/(r+R)): the multiplier identity, a positive bulk at every x != 0 and the
>   integrated local energy decay are PROVED (`morawetz_identity`, `morawetz_neon_bulk`,
>   `morawetzIntegration_proved`, C = 2 max(2, 5A/B)). The variable-medium identity is PROVED pointwise
>   (`morawetz_identity_G`).
> - Galaxy medium (form B about SOB1 A7's monopole): weighted Hardy PROVED on open sets with a field and on the
>   core ball r < rho (`hardy_field_medium`, `galaxy_core`); FAILS on R^3, Lean NO-GO (`capacity_zero`,
>   `galaxy_hardy_fails`): the 1/r far field G <= 2k/(a0 r) gives zero capacity; the centre is not the obstruction.
> - OPEN on R^3: integrated Morawetz for the uniaxial uniform host (linear change of variables); exterior
>   log-Hardy for the galaxy (not attempted); finite propagation speed (assumed via compact support); KM1's
>   reduction off Minkowski (C5 numerics).

Add to the Lean column: `ELV1.D3.morawetzIntegration_proved`, `ELV1.D3.morawetz_identity_G`,
`ELV1.D3.hardy_field_medium`, `ELV1.D3.galaxy_core`, `ELV1.D3.capacity_zero`, `ELV1.D3.galaxy_hardy_fails`.

The row's word stays PROVED (PARTIAL). The R^3 residual becomes "gapless health PROVED (energy, Hardy, Minkowski
Morawetz decay); galaxy weighted Hardy FALSE on R^3 (Lean NO-GO), PROVED on the core and on open sets with a field;
uniform-host Morawetz OPEN".

## 2. Gaps list

- S14b: change "(c) R^3: ... Morawetz decay MODULO a named integration step; galaxy-medium weighted Hardy OPEN" to
  "(c) R^3: gapless health PROVED (energy, Hardy, Minkowski Morawetz decay); galaxy weighted Hardy FAILS on R^3
  (Lean NO-GO, far field), PROVED on the core ball; uniform-host Morawetz OPEN."
- A22 closure checklist, S14b: strike the item "prove `MorawetzIntegration`" (done, missing proof supplied). Replace
  "galaxy weighted Hardy" by "health of the galaxy medium on R^3 without a global Hardy (the global form is false):
  local-in-space statements or a weight that decays at infinity; missing proof". Keep "uniform-host Morawetz:
  missing proof (linear change of variables)".

## 3. Gates

No gate word changes. The NO-GO is about one inequality for the linearised medium; it does not grade the law, and
it does not touch G8b's chain on T^3 or on bounded domains.

## 4. Counts

No count changes in this patch: S14b stays OPEN in the A22 tally because the uniform-host Morawetz and the galaxy's
R^3 health statement remain open. DRV1 decides whether the Minkowski decay alone moves any sub-count.
