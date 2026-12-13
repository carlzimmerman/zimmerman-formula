import QW6PhantomHealth

/-!
TWIN T3 (must FAIL on content): the infinite phantom era read as a bound.

The twin asserts that a finite duration alone bounds the amplification UNIFORMLY in `k`:
`exists C, forall k, exp (k * tau) <= C` for some `tau > 0`.  It is FALSE for every `tau > 0`:
`QW6.exp_unbounded` proves the negation.  This file must not compile.
-/

namespace QW6

theorem twin_bounded_amplification (tau : ℝ) (htau : 0 < tau) :
    ∃ C : ℝ, ∀ k : ℝ, Real.exp (k * tau) ≤ C := by
  refine ⟨1, fun k => ?_⟩
  positivity

end QW6

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
