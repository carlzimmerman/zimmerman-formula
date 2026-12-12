import BHW1
/-! BHW1 control for twin T3 (must COMPILE): the twin's file with the mutation undone, so the twin's failure is due
to the mutation and not to the form of the file.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open BHW1 FEQ1 BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff
theorem BHW1_T3_control : (fun i : Fin 4 => if i = 1 then (2 : ℝ) else if i = 2 then Real.pi / 2 else 0) ∈ D6 (UW 1 0) :=
  horizon_variation.2.1
