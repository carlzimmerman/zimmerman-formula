import QW6PhantomHealth

/-! Control for TWIN T3 (must COMPILE): the negation, with an explicit witness. -/

namespace QW6

theorem control_exp_beats_ten : ∃ k : ℝ, (10 : ℝ) < Real.exp (k * 1) :=
  exp_unbounded 1 10 (by norm_num)

end QW6

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
