# ELV1 -> DRV1 spine patch 6: S14b on R^3, Morawetz decay on a class with content

DRV1 or a later step applies this patch; ELV1 edits no DRV1 file. Source: `RESULT_A5.md`. Lean: library `ELV1`,
modules `Slice6`, `Window6`, `Witness6` (namespace `ELV1.D3`), on [propext, Classical.choice, Quot.sound]
(`elv1_a5_axioms.out`). Carl's decision (2026-12-11). Information only; changes no gate word. It supersedes patch 5's
integrated-decay line; the rest of patch 5 (galaxy Hardy, R^3 NO-GO, M1G) stands.

## 1. `SPINE.md` section 1, row S14b

In the R^3 clause, the Morawetz bullet reads:

> - Morawetz (Minkowski, Neon's f = r/(r+R)): the identity and a positive bulk at x != 0 are PROVED. Integrated
>   local energy decay int_0^T int bulk <= 2 max(2, 5A/B) E(0) is PROVED for C^2 solutions with the wave equation
>   and a compact spatial support on the window (-1, T+1) (`morawetzIntegrationW_proved`), and for A3's locally
>   uniform class (`morawetz_locallyUniform`). The class is WITNESSED: a non-zero incoming spherical wave is in it
>   and has E(0) > 0, so the bound fails with C = -1 (`witness_mem`, `witness_ne_zero`, `morawetzW_not_neg`).
>   A4's `morawetzIntegration_proved` is not cited: its class is {0} (NVA1).

In the Lean column, replace `ELV1.D3.morawetzIntegration_proved` with `ELV1.D3.morawetzIntegrationW_proved`,
`ELV1.D3.morawetz_locallyUniform` and `ELV1.D3.morawetzW_not_neg`.

## 2. Gaps list and A22 checklist

- S14b (c) R^3: "Minkowski Morawetz decay" stays PROVED, now on the window class (witnessed). Add "finite
  propagation speed: missing proof (the window class assumes compact support on the window)".
- NVA1's flag on `MorawetzIntegration` is answered: restated, re-proved, witnessed.

## 3. Gates and counts

No gate word or count changes. S14b stays OPEN in the A22 tally (uniform-host Morawetz; galaxy health on R^3 without
a global Hardy).
