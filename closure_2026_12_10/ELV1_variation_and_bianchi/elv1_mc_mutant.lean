import ELV1.Variation3

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

variable {n : ℕ}

theorem stationary3_iff_mutant {L L' : ℝ → ℝ} {ρ φ : (Fin (n + 1) → ℝ) → ℝ} {a b : Fin (n + 1) → ℝ}
    (hab : a ≤ b) (hL : ∀ s, HasDerivAt L (L' s) s) (hL' : Continuous L')
    (hρ : ContinuousOn ρ (Icc a b)) (hφ : ContDiff ℝ 1 φ) {V : Set (Fin (n + 1) → ℝ)}
    (hV : IsOpen V) (hUV : Icc a b ⊆ V) (hJ : ∀ i, ContDiffOn ℝ 1 (flux L' φ i) V) :
    Stationary3 L ρ a b φ ↔ ∀ x ∈ openBox a b, divV (fun i => pdi φ i) x = ρ x := by
  constructor
  · intro hst
    have hDJc : ContinuousOn (divV (flux L' φ)) V := by
      unfold divV
      exact continuousOn_finsetSum _ fun i _ =>
        ((hJ i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const
    have hfc : ContinuousOn (fun x => ρ x - divV (flux L' φ) x) (openBox a b) :=
      (hρ.mono (openBox_subset a b)).sub (hDJc.mono ((openBox_subset a b).trans hUV))
    have := fundamental_lemma3 hfc (fun η hT =>
      (first_variation3_EL hab hL hL' hρ hφ hV hUV hJ hT).unique (hst η hT))
    intro x hx; have := this x hx; linarith
  · intro hEL η hT
    have h := first_variation3_EL hab hL hL' hρ hφ hV hUV hJ hT
    have h0 : (∫ x in Icc a b, η x * (ρ x - divV (flux L' φ) x)) = 0 := by
      refine setIntegral_eq_zero_of_forall_eq_zero (fun x _ => ?_)
      by_cases hx : x ∈ openBox a b
      · rw [hEL x hx, sub_self, mul_zero]
      · rw [test_zero_off hT hx, zero_mul]
    rwa [h0] at h

end ELV1.D3
