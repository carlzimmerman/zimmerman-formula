import QW6LagInverse

/-! Control for W3: the inverse derivative with the mutation undone, `Lambda_u = 1/J`. Compiles. -/

open Set Filter
open scoped Topology
open QW6Lag

example {X Λ : ℝ → ℝ} {J lam : ℝ} (hX : HasStrictDerivAt X J lam) (hJ : J ≠ 0)
    (hΛ : ∀ᶠ x in 𝓝 lam, Λ (X x) = x) :
    deriv Λ (X lam) = 1 / J :=
  inverse_deriv_eq hX hJ hΛ

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
