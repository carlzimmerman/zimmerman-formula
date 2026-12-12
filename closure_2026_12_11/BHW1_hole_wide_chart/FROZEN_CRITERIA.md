# BHW1 — FROZEN CRITERIA: the stealth hole on the wide chart, on the smooth class

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Committed alone, before any BHW1 proof, build script or result.

## Why

NVA1 (origin ec31830188) found that the record's integrated statement on the wide Painleve-Gullstrand chart,
`BHS1H.A9.stationary_on_wide_domain` (variations supported across the horizon and in the interior), quantifies over
a class that holds only the zero variation. HIL1 and FEQ1 repaired the chart between the horizons. The wide chart
has no repaired statement. FEQ1's first-variation formula holds for every smooth P = 0 background on an open set of
R^4, and HIL1 has the hole's geometry on any open radial set with r > 0 and f < 1, so the repair is a matter of
putting them together.

## Statements (fixed now)

The statements were type-checked with proofs left out against the compiled FEQ1 lane before this freeze. They are
in `BHW1_STATEMENTS_FROZEN.txt`, SHA-256
`4d45d36326958bcb3d1e2c3062ac1772de71216dc7f0aa04286ca8bfacbf8db8`.

- Definition `UW M Lam = {r | 0 < r and f(r) < 1}` (no condition f > 0), chart `D6 (UW M Lam)` (off the axis).
- W0 `old_sub_wide`, `nonpos_in_wide`: the old chart is inside; every radius with f <= 0 is inside.
- W1 `wide_background`: the hole (inverse metric `giS s M Lam`, clock T, P = 0, multiplier 0) is a background of
  FEQ1's class on the wide chart.
- W2 `wide_densities_zero`: the metric, clock and P densities of FEQ1 vanish at every point of the wide chart
  (s^2 = 1, W(0) = F(0) = 0).
- **W3** `wide_total_stationary`: for every variation of FEQ1's smooth class on the wide chart, the total action
  difference of (A) has derivative 0 at 0.
- W4 `horizon_variation`, W5 `interior_variation` (M = 1, Lam = 0): a horizon point (r = 2, f = 0) and an interior
  point (r = 1, f = -1) lie in the wide chart, the horizon point is not in the old chart, and at each an admissible
  variation is non-zero in the metric and clock fields.
- W6 `wide_value_ne_zero`: on the same chart and class, with the clock 2T in place of T (not a solution), the
  total first variation is a number different from zero for some variation. So W3 is not a statement about zero.

## Words

- **STATIONARY ON THE WIDE CHART (THROUGH THE HORIZON)** iff W0 to W5 are proved as frozen.
- suffix **; VALUE NON-ZERO OFF THE SOLUTION** iff W6.
- **PROVED MODULO <names>** if a frozen statement stays open or needed a changed hypothesis (shown beside it).
- **NOT PROVED** if W3 is open.

## Checks

- Build from source into an empty folder outside the repository, with the record's build folder off the search
  path: the record modules of the import closure, HIL1, FEQ1, then the lane; every module exit 0.
- Axioms: every theorem under the namespace `BHW1` on `[propext, Classical.choice, Quot.sound]` or fewer; no
  `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by` in code lines.
- Statements compared with the frozen file by script.
- Twins (each must fail to compile), each with a control (mutation undone, must compile): T1 W3 claimed on the
  chart with the axis included (`{y | y 1 ∈ UW M Lam}`); T2 W3 with the clock 2T; T3 W4 claiming the horizon point
  lies in the old chart.
- Anchors: record sources of the import closure unchanged before and after.

## Limits (stated now)

- One chart, off the axis, r > 0. Nothing at r = 0, on the axis, or about the bifurcation sphere (not in this
  chart). No atlas, no boundary term; action differences only.
- The P = 0 sector, with W(0) = F(0) = 0 and W'(0) = 0 as in FEQ1.
- A stationary point of the action; nothing about stability or perturbations.
- No file of BHS1, HIL1, FEQ1 or DRV1 is edited. Gate card and spine counts untouched.
