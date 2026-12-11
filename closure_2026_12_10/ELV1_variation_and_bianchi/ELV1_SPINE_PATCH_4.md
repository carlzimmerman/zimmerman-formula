# ELV1 -> DRV1 spine patch 4: S14b on R^3, gapless health statements

DRV1 or a later step applies this patch; ELV1 edits no DRV1 file. Source: `RESULT_A3.md`. Lean: library `ELV1`,
modules `Wave4`, `Hardy3`, `Energy4`, `Morawetz4` (namespace `ELV1.D3`). Every A3 theorem depends only on propext,
Classical.choice and Quot.sound (`elv1_a3_axioms.out`). Carl's decision (2026-12-11). Information only; changes no
gate word.

## 1. `SPINE.md` section 1, row S14b

Keep the T^3 content (SOB1 A4) and add an R^3 clause to the status column:

> R^3 (no spectral gap; ELV1 A3): S14b-R3 GAPLESS HEALTH PROVED.
> - Conserved energy E = (1/2) int (K psi_t^2 + G grad psi . grad psi) for K psi_tt = div(G grad psi) with any
>   time-independent C^1 symmetric medium, for compactly supported C^2 solutions: `ELV1.D3.energy_conserved`,
>   `ELV1.D3.km1_energy_conserved`.
> - E >= 0 for K >= 0 and G >= 0; coercive for K >= K0 > 0 and G >= c0 I (`energy_nonneg`, `energy_coercive`).
> - Flat Hardy (1/4) int psi^2/|x|^2 <= int |grad psi|^2, and its medium form for G >= c0 I (`hardy3`,
>   `hardy3_medium`).
> - Morawetz (Minkowski, Neon's f = r/(r+R)): the multiplier identity and a positive bulk at every x != 0 are PROVED
>   (`morawetz_identity`, `morawetz_neon_identity`, `morawetz_neon_bulk`). The integrated local energy decay is
>   PROVED MODULO `ELV1.D3.MorawetzIntegration` (named Prop).
> - OPEN on R^3: the weighted Hardy inequality for the degenerate galaxy medium; Morawetz for the uniaxial host and
>   the galaxy; finite propagation speed (assumed via compact support); KM1's reduction to K psi_tt = div(G grad psi)
>   off Minkowski (C5 numerics).

Add to the Lean column: `ELV1.D3.energy_identity`, `ELV1.D3.energy_conserved`, `ELV1.D3.km1_energy_conserved`,
`ELV1.D3.energy_nonneg`, `ELV1.D3.energy_coercive`, `ELV1.D3.hardy3`, `ELV1.D3.hardy3_medium`,
`ELV1.D3.morawetz_identity`, `ELV1.D3.morawetz_neon_bulk`.

The row's word stays PROVED (PARTIAL). The R^3 part of its residual changes from "OPEN: no spectral gap, J
unbounded" to "G8b's spectral chain does not lift to R^3; replaced by gapless health (energy + Hardy PROVED;
Morawetz decay MODULO MorawetzIntegration; galaxy weighted Hardy OPEN)".

## 2. Gaps list

- S14b: change "(c) R^3: OPEN" to "(c) R^3: gapless health PROVED (energy, Hardy); Morawetz decay MODULO a named
  integration step; galaxy-medium weighted Hardy OPEN."

## 3. Gates

No gate word changes. G8b's chain stays proved on T^3 and modulo FormDomain on bounded domains (SOB1 A4). On R^3 the
health statement is the energy statement, not the spectral chain.

## 4. Media, for the record

- Minkowski: E, H, H2 and M (modulo M3).
- Uniform host: E; H2 when its constant G is positive definite; Morawetz not done (needs a linear change of
  variables).
- Galaxy: E given C^1 symmetric K(x), G(x); weighted Hardy and Morawetz OPEN.
