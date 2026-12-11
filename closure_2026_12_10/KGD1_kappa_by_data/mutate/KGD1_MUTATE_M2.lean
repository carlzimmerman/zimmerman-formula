import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Real.Pi.Bounds
/-! KGD1 MUTATE M2: the resolving-power width claimed at 0.03 (true (1/2 - kG)/2 < 0.0197). Must FAIL.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/
open Real
theorem width_wrong : (0.03 : ℝ) < (1 / 2 - Real.sqrt (2 / (3 * π))) / 2 := by
  have h : (0.4606 : ℝ) < Real.sqrt (2 / (3 * π)) := by
    rw [Real.lt_sqrt (by norm_num)]
    have := Real.pi_lt_d6
    have hpi : 0 < π := Real.pi_pos
    rw [lt_div_iff₀ (by positivity)]
    nlinarith
  linarith
