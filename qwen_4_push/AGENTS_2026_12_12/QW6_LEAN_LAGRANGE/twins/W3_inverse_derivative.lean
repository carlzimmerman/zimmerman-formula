import QW6LagInverse

/-! Twin W3: the inverse-function step. The mutation replaces `1/J` by `J`: the label derivative
would be its own reciprocal. Fails on content. -/

open Set Filter
open scoped Topology
open QW6Lag

example {X Λ : ℝ → ℝ} {J lam : ℝ} (hX : HasStrictDerivAt X J lam) (hJ : J ≠ 0)
    (hΛ : ∀ᶠ x in 𝓝 lam, Λ (X x) = x) :
    deriv Λ (X lam) = J := by
  rw [inverse_deriv_eq hX hJ hΛ]
  field_simp

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
