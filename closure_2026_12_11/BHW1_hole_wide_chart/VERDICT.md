# BHW1 — VERDICT: the stealth hole on the wide chart, on the smooth class

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md`, committed alone first (57a44ae807), with the statements fixed by SHA-256
(`BHW1_STATEMENTS_FROZEN.txt`).

## Word

**STATIONARY ON THE WIDE CHART (THROUGH THE HORIZON) ; VALUE NON-ZERO OFF THE SOLUTION.**

All 9 frozen declarations are in `BHW1.lean` with their statements unchanged (compared by script).

## What is proved

On the Painleve-Gullstrand chart of the Schwarzschild-de Sitter hole with r > 0 and f < 1, off the axis (so the
black-hole horizon f = 0 and the interior f < 0 are inside the chart):

- W1 `wide_background`: the hole (inverse metric `giS s M Lam`, clock T, P = 0, multiplier 0) is a smooth P = 0
  background with a timelike clock.
- W2 `wide_densities_zero`: FEQ1's metric, clock and P densities vanish at every point (s^2 = 1,
  W(0) = F(0) = 0).
- **W3** `wide_total_stationary`: for every smooth compactly supported variation of all four fields on that chart,
  the total action difference of (A) has derivative 0. The support may cross the horizon or lie inside it.
- W4, W5: for M = 1, Lam = 0 the horizon point (r = 2) and an interior point (r = 1) are in the chart, the horizon
  point is not in the old chart, and at each an admissible variation is non-zero in the metric and clock fields.
- W6 `wide_value_ne_zero`: with the clock 2T in place of T (not a solution) the total first variation is a number
  different from zero for a bump on the (0,0) metric entry; K E_00 = -r^2 sin(theta) mu^2 (3 + 2/r)/4 < 0 on the
  chart. So W3 is not a statement about zero.

This replaces, on a class with content, the record's `BHS1H.A9.stationary_on_wide_domain`, which NVA1 showed holds
only for the zero variation. It goes through FEQ1's general first-variation formula; nothing is cited.

## Build (run of record)

`build_bhw1.py`, run by the lead into an empty folder outside the repository, with the record's own build folder
taken off the search path (only Mathlib and its dependencies are pre-compiled). Lean 4.34.0-rc2, Mathlib
85e3a25e006c.

- 62 record modules of the import closure (the record chain, HIL1, FEQ1) and the lane's module, each compiled from
  source, one Lean process at a time: every one exit 0 (`bhw1_build.out`). Lane Lean: 309 lines.
- Axioms (`bhw1_axioms.out`): all 26 theorems under the namespace `BHW1`, listed by a Lean command that walks the
  environment: `[propext, Classical.choice, Quot.sound]` or fewer; none non-standard; no `sorryAx`.
- Source scan: 0 code lines with `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`.
- Wall time 303 s; peak resident memory 6.53 GB.

## Checks by the lead

- Statements: 9 of 9 identical to the frozen file, whose SHA-256 matches the criteria.
- The proof uses the record's lemmas for the hole only through re-proved versions on the wide radial set; the
  record's own versions are stated between the horizons but their proofs need only r > 0 and f < 1.
- Twins as frozen, each with a control: 3 of 3 twins fail to compile and 3 of 3 controls compile
  (`bhw1_twins.out`). T1 (axis included) and T3 (horizon point in the old chart) fail with a type mismatch; T2
  (clock 2T) fails by a timeout of the definitional-equality check, and W6 proves separately that the statement T2
  claims is false for some variation.
- Anchors: the 62 record sources have the same SHA-256 before and after (`bhw1_anchors.out`).

## Departures

- D1. None from the frozen statements. Helper lemmas only, all in `BHW1.lean`.

## Limits

- One chart, off the axis, r > 0. Nothing at r = 0, on the axis, or about the bifurcation sphere (not in this
  chart). No atlas, no boundary term; action differences only.
- The P = 0 sector, with W(0) = F(0) = 0 and W'(0) = 0.
- A stationary point of the action. Nothing about stability or perturbations, and a Lean proof is not evidence
  about nature.
- No file of BHS1, HIL1, FEQ1 or DRV1 is edited. Gate card (10 PASS, 4 FAIL, 2 NOT DECIDED, 1 NO-GO) and the
  spine's counts are untouched. For DRV1: row S18's checklist item on the wide domain can point at
  `BHW1.wide_total_stationary`; the grading is DRV1's.
