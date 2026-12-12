import BHS1.R.Witness

/-! BHN2 Lean twin control: the statement as the note states it (the twin BHN2_TWIN_point.lean with its mutation undone).
It must compile. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open BHS1.A5 BHS1.A6 BHS1.A11

theorem bhn2_twin_point : pt 4 ∈ D6 (US 1 0) := chart_point
