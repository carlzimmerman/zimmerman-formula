# Proposed text for row S18 of the derivation spine (DRV1). A proposal only: the word belongs to DRV1

> **27 December 2026, addendum A26 of the spine:** row S18 was graded again and stays OPEN, now only for a sentence on light rays. Of the three things asked below, the narrow "is" was not accepted: A26 proved instead that among all round metrics that stay the same while a clock of unit rate runs (P = 0, no multiplier) only this one will do, and for Lambda > 0 a space of constant area radius. That the clock is not derived is said in the row. The clause on pictures of black holes left the row. OPR2's theorems are cited in it. The row's text in `SPINE.md` is the one that counts.
>
> **27 December 2026, addendum A27 of the spine:** row S18 was graded once more and stays OPEN. What light does around the hole is proved in Lean now, but the graded sentence had a clause on clocks that is false at one corner. OPR2's theorems are cited in the row; `OPR2.shadow` no longer is, because the rays themselves are followed now. The action on record is another one. The row's text in `SPINE.md` is the one that counts.

The capstone `OPR2.row_S18` compiles with the three standard axioms (`opr2_build.txt`, `opr2_axioms.txt`). Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.

## If DRV1 takes the narrow reading (the row's own words)

> | S18 (A11, new) | **PROVED** (scope below) | OPR2 (`OPR2.row_S18`), HIL1, FEQ1, BHW1 | A static, spherical, vacuum
> configuration of action (A) with P = 0, lambda = 0 and the clock on Painleve-Gullstrand time (Q = 1, A = 0, charge 0) is
> stationary for every smooth compactly supported variation of all fields exactly when v^2 = 2M/r + Lam r^2/3
> (Schwarzschild-de Sitter). Shown on one chart with the axis, the horizons and the inside in it: all of space but the
> centre for M > 0, Lam >= 0. No universal horizon (u.chi = -1); circular light ray only at r = 3M; shadow edge
> 3 sqrt 3 M (Lam = 0). Premises: none cited; W and F need only be continuous near 0, with W(0) = W'(0) = F(0) = 0, which
> the theory's own W meets. SCOPE: the clock is an input (`OPR2.clock_not_forced`: other static clocks with d_T tau = E
> are stationary on the same hole). NOT IN THE ROW: r = 0; the bifurcation sphere with another clock; clocks that are not
> static; a hole inside a law zone; static metrics that are not a radial flow v(r) on flat space. The EHT comparison is an observation with provisional bounds, not part of the
> derivation. |

Three things DRV1 has to accept for this: that the clock is part of the row's statement and not something it derives; that
"is" means "among radial flows v(r) on this clock" (uniqueness among all static spherical metrics is not proved); and that
the EHT clause moves out of the graded text. If any is refused, the word stays OPEN.

## If DRV1 takes the wide reading (checklist A22)

> S18 stays **OPEN**. OPR2 settles items 1 and 2, and the axis half of item 5, on one chart, with no cited premise. Left:
> item 3 (Novikov clock and its field equations through the bifurcation sphere, not in Lean), item 4 (the same for
> Lam > 0), r = 0 in item 5 (nothing to prove: the curvature diverges, state it as an exclusion), item 6 (clocks that are
> not static).

## Either way

- Cite `OPR2.hole_stationary` in place of the integrated theorems on the spherical chart: those leave the axis out and ask
  for a W that is continuous everywhere, which action (A)'s own W is not (`OPR2.law_qualifies`).
- Do not cite `BHS1H.A9.stationary_on_wide_domain`: its class of variations holds only the zero variation (NVA1).
- Wording: "the static hole of (A) is" should read "with the clock on Painleve-Gullstrand time, the static hole of (A) is".
- Do not cite `QW5.S18Phi.stealth_action_stationary_pg`: its file does not compile. `OPR2.hole_stationary` covers what it aimed
  at.
