# HIL1 patch for DRV1's spine (for DRV1 to apply; not applied by HIL1)

> **27 December 2026, addendum A26 of the spine:** row S18 was graded again and stays OPEN, now only for a sentence on light rays. Items 1 and 2 of the checklist below count as met. The sub-statement S18-chart and its word are not used any more. The row's text in `SPINE.md` is the one that counts.
>
> **27 December 2026, addendum A27 of the spine:** row S18 was graded once more and stays OPEN. What light does around the hole is proved in Lean now, but the graded sentence had a clause on clocks that is false at one corner. Items 3, 4 and 6 of the checklist below are not met and are not part of the row. The row's text in `SPINE.md` is the one that counts.

Origin: HIL1 (criteria 5f1ef9af0c, result ca4a122ffc; on origin at aaad9fd41d). Carl's decision (2026-12-11).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

HIL1 changes no count and no row word by itself. It closes two checklist items of A22 and gives DRV1 what it needs to
regrade one sub-statement.

## A22 checklist, row S18

- Item 1 (Hilbert's variation proved in Lean on the chart): **done**. `HIL1.hilbert_variation` (H2),
  `HIL1.first_variation_density` (H1); for every smooth inverse-metric background with det < 0 on an open set of R^4
  and every smooth symmetric variation with compact support. Module `HIL1_Main` (with `HIL1_Defs`, `HIL1_Alg`,
  `HIL1_Calc`, `HIL1_Joint`, `HIL1_Pointwise`).
- Item 2 (FLAG: `VarOK` may be the zero class): **verified and repaired**. `HIL1.varOK_trivial` and
  `HIL1.hilbertIntegrated_zero` prove the flag. The class is restated as `HIL1.A7s.VarOKs` (`ContDiff ℝ ∞`, compact
  support in the chart); the matter part of A7 is re-run on it in `HIL1_Matter`, and `HIL1.hilbert_sds`,
  `HIL1.gravity_first_variation_zero`, `HIL1.total_action_stationary`, `HIL1.varOKs_nontrivial` give the integrated
  statements on a class that is not trivial.
- Items 3 to 6 (bifurcation sphere, Lambda > 0 bifurcation spheres, r = 0 and the axis, non-static clocks): untouched.

## A9 table, row S18 (word for DRV1 to decide)

Add to modules: `HIL1_Defs`, `HIL1_Main`, `HIL1_Matter`, `HIL1_SdS`, `HIL1_Cert` (lane folder
`closure_2026_12_11/HIL1_hilbert_variation/`; `build_hil1.sh` rebuilds them from zero).

Proposed residual text:
> on the Painleve-Gullstrand chart the stealth hole makes the total action of (A) stationary under every smooth
> compactly supported variation of all fields (`HIL1.total_action_stationary`, with s^2 = 1 and A7's hypotheses on W
> and F); Hilbert's variation is proved on the chart (`HIL1.hilbert_variation`), not cited; BHS1 A7's `VarOK` held
> only the zero variation (`HIL1.varOK_trivial`) and is superseded by `HIL1.A7s.VarOKs`. Remaining: checklist items 3
> to 6.

A14's disclosed word for the sub-statement S18-chart named Carroll (4.66) as the cited theorem. With H2 the
sub-statement no longer rests on a citation. Whether S18-chart's word changes, and whether S18 itself stays OPEN on
items 3 to 6, is DRV1's grading.

## A22 checklist, row S12d, item 1

Add a note: HIL1 has a chart-level curvature engine for a general inverse-metric field (`HIL1.GamG`, `RicG`, `RsG`,
`EinG`, with `HIL1.RicG_symm`) and the gravitational half of the covariant variation of (A) for a general background
(`HIL1.hilbert_variation`, `HIL1.isELDensity_einstein`, `HIL1.elDensity_unique`). The matter half of (A) for a general
background is still PNX1's sympy; in Lean it exists at the stealth hole only (`HIL1_Matter`).

## Certificate (information for S18 and FPC1's notes)

`HIL1.GravPremisesA` is GRAVCERT's premise structure with the cited Hilbert field replaced by "ELgrav is an
Euler-Lagrange density of the Lean-defined action difference"; `HIL1.gravity_certified_from_action` gives the master
theorem's seven blocks for it and `HIL1.gravPremisesA_nonempty` a model on each footing.

## Published note

The black-hole note (DOI 10.5281/zenodo.25096659) describes A7's class as smooth. HIL1 does not edit it. A corrected
version is Carl's decision.
