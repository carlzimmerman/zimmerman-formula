import BHS1.R.Witness

/-! BHN2 Lean twin: the note's sentence on BHS1.A11.chart_point with the radius 2 (the horizon, f = 0) in place of 4. It must FAIL: the point r = 2 is not in the chart domain 0 < f < 1. The control (controls/BHN2_TWIN_point.lean) is the same file with the mutation undone and
must compile. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open BHS1.A5 BHS1.A6 BHS1.A11

theorem bhn2_twin_point : pt 2 ∈ D6 (US 1 0) := chart_point
