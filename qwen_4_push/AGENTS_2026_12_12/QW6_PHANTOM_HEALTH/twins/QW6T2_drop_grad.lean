import QW6PhantomHealth

/-!
TWIN T2 (must FAIL on content): the gradient term dropped.

The twin asserts that the instability survives with the gradient coefficient removed
(`c_s^2 := 0`): for every `k_max` there is a larger `k` with `0 * k^2 < 0`.  It is FALSE — with no
gradient term the symbol is identically zero, amplification 1, zero growth
(`QW6.marginal_zero_growth`).  This file must not compile.
-/

namespace QW6

theorem twin_growth_without_gradient (kmax : ℝ) :
    ∃ k : ℝ, kmax < k ∧ (0 : ℝ) * k ^ 2 < 0 := by
  refine ⟨kmax + 1, by linarith, ?_⟩
  ring_nf

end QW6

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
