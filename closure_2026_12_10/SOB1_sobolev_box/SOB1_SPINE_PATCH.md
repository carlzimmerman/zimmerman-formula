# SOB1 patch for DRV1's spine (for DRV1 to apply; not applied by SOB1)

Origin: SOB1 (criteria 58408d4f18; result: see RESULT.md). Carl's decision (2026-12-10). Counts do not change: 26
PROVED, 2 POSTULATE, 1 FITTED, 5 OPEN. No row changes word. Two residuals narrow, and S10c-disc gains a note.

## A9 table, row S2b (stays OPEN)

Add to modules: `SOB1/Direct, Diag, Box, Space, Pointwise, Functional, Link`.

Replace the residual text with:
> continuum AQUAL on boxes PROVED except one lemma (SOB1): on any box Q, for every g in L^2(Q; R^d) and rho in
> L^2(Q), form B's functional has exactly one minimiser in H^1_0(Q) (sine-series H^1_0; `SOB1.Box.aqual_existsUnique`)
> and it satisfies the weak EL against all of H^1_0(Q) (`SOB1.Box.aqual_weak_EL`). Poincare (`SOB1.Box.poincare`) and
> Rellich (`SOB1.Box.rellich`) are proved. Remaining: (i) `test_mem_H10` (completeness of the Dirichlet sine system, so
> that ELV1's test functions lie in H^1_0(Q); with it, `SOB1.Box.aqual_stationary_ELV1` / `aqual_strong_ELV1` link to
> ELV1); (ii) regularity of the minimiser (C^1 / C^2); (iii) domains other than boxes, and R^3.

Theorems to cite: `SOB1.Box.aqual_exists`, `SOB1.Box.aqual_unique`, `SOB1.Box.aqual_existsUnique`,
`SOB1.Box.aqual_weak_EL`, `SOB1.Box.poincare`, `SOB1.Box.rellich`, `SOB1.Box.phi_orthonormal`,
`SOB1.Box.grad_orthonormal`, `SOB1.Box.Grad_hasSum`, `SOB1.Box.U_hasSum`, `SOB1.Box.aqual_stationary_ELV1`,
`SOB1.Box.aqual_strong_ELV1`; abstract: `SOB1.exists_min`, `SOB1.unique_min`, `SOB1.EL_of_min`, `SOB1.weak_extract`.

## A9 table, row S10c-disc (stays OPEN; residual text unchanged)

Append a note:
> SOB1 supplies the continuum target on boxes, `SOB1.Box.aqual_existsUnique`. Gamma-convergence of a variational lattice
> to it is not proved (SOB1 T11 was not attempted).

## A9 table, row S14b (stays OPEN)

Add to modules: `SOB1/Forms`. Replace "no Sobolev spaces with boundary conditions, closed forms or Friedrichs extension
in Mathlib" with:
> H-W, H-R, H-T NOT DISCHARGED. Box / Dirichlet / real analogues PROVED (SOB1): `SOB1.Box.bw_bounded`,
> `SOB1.Box.spectral_gap` (B-W); `SOB1.Box.bt_lower`, `bt_upper`, `bt_symm` (B-T: pointwise delta <= Hinv <= K^-1
> integrates to delta <= T <= K^-1); `SOB1.Box.br_existsUnique` (B-R, Lax-Milgram). G8b's statements need the
> graded spherical shell with a Neumann inner face, over complex scalars.

The other residuals in this row (KM1 sympy, C5 WKB) are unchanged.

## Axioms

All cited SOB1 theorems: [propext, Classical.choice, Quot.sound] (`closure_2026_12_10/SOB1_sobolev_box/sob1_axioms.out`,
48/48). Adding them to `drv1_cert_inventory` needs `import SOB1` in DRV1's axiom file. SOB1 imports DRV1.Lattice and
ELV1.Domain3; DRV1 does not import SOB1, so there is no cycle unless DRV1.Spine imports SOB1.
