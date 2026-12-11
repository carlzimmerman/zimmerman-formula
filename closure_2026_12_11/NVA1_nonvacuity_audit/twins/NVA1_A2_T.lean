import DRV1.BiPotential

/-!
# NVA1 part A2, twin: `NVA1.A2.nontriv_testU` with the bump replaced by the zero function. MUST FAIL to compile.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

open Set Metric ELV1.D3

namespace NVA1.A2T

theorem nontriv_testU_zero :
    IsTestU (ball (0 : Fin 3 → ℝ) 1) (fun _ => (0 : ℝ)) ∧ (fun _ : Fin 3 → ℝ => (0 : ℝ)) (0 : Fin 3 → ℝ) ≠ 0 := by
  refine ⟨⟨contDiff_const, HasCompactSupport.zero, ?_⟩, ?_⟩
  · simp
  · norm_num

end NVA1.A2T
