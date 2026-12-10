import SOB1

open MeasureTheory Real Set

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

theorem ell_weight_zero_twin (σ : Fin (n + 1) → Bool) (f : B.L2Q)
    (h : ∀ k : Mode n, ∫ x, B.rawMode σ k x * f x ∂B.μ = 0) (a : C(B.X, ℝ)) :
    B.ellL f (a * B.modeC σ (k0 σ)) = 0 := by
  have hZ : IsClosed {a : C(B.X, ℝ) | B.ellL f (a * B.modeC σ (k0 σ)) = 0} :=
    isClosed_eq ((B.ellL_continuous f).comp (continuous_mul_const _)) continuous_const
  have hM : ((B.M σ : Set C(B.X, ℝ))) ⊆ {a | B.ellL f (a * B.modeC σ (k0 σ)) = 0} := by
    intro b hb
    exact B.ellL_S σ f h _ (hb _ (Submodule.subset_span ⟨_, rfl⟩))
  have hcl : closure ((B.M σ : Set C(B.X, ℝ))) = Set.univ := by
    rw [← Subalgebra.topologicalClosure_coe, B.M_dense σ]; rfl
  have : a ∈ closure ((B.M σ : Set C(B.X, ℝ))) := by rw [hcl]; trivial
  exact hZ.closure_subset_iff.2 hM this

end Box

end SOB1
