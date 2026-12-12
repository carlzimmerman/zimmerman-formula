import BHW1
/-! BHW1 twin T3 (must FAIL to compile): the horizon point of W4 claimed to lie in the old chart (between the horizons), from the lane's theorem unchanged.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open BHW1 FEQ1 BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff
theorem BHW1_T3 : (fun i : Fin 4 => if i = 1 then (2 : ℝ) else if i = 2 then Real.pi / 2 else 0) ∈ D6 (US 1 0) :=
  horizon_variation.2.1
