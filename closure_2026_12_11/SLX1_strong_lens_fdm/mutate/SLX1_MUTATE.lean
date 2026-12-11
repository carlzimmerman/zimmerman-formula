import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Order.Monotone.Basic
import Mathlib.Tactic

/-! SLX1 MUTATE twin: planted false claims proved with the true file's tactics; must FAIL to compile.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

namespace SLX1M

noncomputable section

def nuB (y : ℝ) : ℝ := 1 / 2 + Real.sqrt (1 / 4 + 1 / y)
def fDM (n : ℝ) : ℝ := 1 - 1 / n

-- planted: f rises with y (false; it falls)
theorem fDM_nuB_monotone : MonotoneOn (fun y => fDM (nuB y)) (Set.Ioi 0) := by
  intro a ha b _ hab
  unfold fDM nuB
  have h1 : 1 / b ≤ 1 / a := one_div_le_one_div_of_le ha hab
  have h2 : Real.sqrt (1 / 4 + 1 / b) ≤ Real.sqrt (1 / 4 + 1 / a) := Real.sqrt_le_sqrt (by linarith)
  linarith

-- planted: nu_B below one (false)
theorem nuB_lt_one (y : ℝ) (hy : 0 < y) : nuB y < 1 := by
  unfold nuB
  have : (0 : ℝ) ≤ Real.sqrt (1 / 4 + 1 / y) := Real.sqrt_nonneg _
  linarith

end

end SLX1M
