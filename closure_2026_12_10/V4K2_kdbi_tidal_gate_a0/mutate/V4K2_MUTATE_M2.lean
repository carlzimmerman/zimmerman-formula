import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Algebra.BigOperators.Fin

/-! V4K2 MUTATE twin M2 (must FAIL to compile): destabilising sign claimed at tau = 1/4 (true threshold 1/2).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. -/

theorem coeff_pos_M2 : (0 : ℝ) < 4 * (3 / 4) * (1 / 4) / (1 + 1 / 4) - 1 := by
  norm_num
