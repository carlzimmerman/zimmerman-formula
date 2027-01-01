import LCC24_Any

/-!
# LCC24, part C beyond round slices: the clock's rate on a slice of any shape, with any number of singular points

On a curved slice with the lengths h the rate N of an even clock solves Delta N = V N, where V >= 0 is the bending squared plus the matter.
Written over a flat picture E of the slice: div(a grad N) = m N with a = sqrt(det h) times the inverse of h, a positive linear map at each
place, and m = sqrt(det h) V >= 0. With the rule the equation is tested with functions that need not vanish at the singular points. a and m
are asked for almost everywhere only, so nothing is said about them at the singular points.
C4, the abstract statement (Lax and Milgram), is at the end.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [CompleteSpace E]
  [MeasurableSpace E] [BorelSpace E]

/-- N is a rate on the slice (a, m), with the rule: it changes by a bounded amount per length, obeys the equation tested with every smooth
function of bounded reach, and tends to one far away -/
structure RateOn (a : E → E →L[ℝ] E) (m N : E → ℝ) : Prop where
  lip : ∃ K, LipschitzWith K N
  flow : LocallyIntegrable (fun x => a x (∇ N x)) volume
  mass : LocallyIntegrable (fun x => m x * N x) volume
  tested : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∫ x, (⟪a x (∇ N x), ∇ φ x⟫_ℝ + m x * N x * φ x) = 0
  far : Tendsto N (cocompact E) (𝓝 1)

/-- The comparison behind this file. F a flow with the source h; w a function that stays below eps far away, such that where w > eps the
flow goes up w and the source is not negative. Then w stays below eps everywhere. -/
theorem stays_below [Nontrivial E] {F : E → E} {h w : E → ℝ} {K : ℝ≥0} {ε : ℝ} (hF : LocallyIntegrable F volume)
    (hh : LocallyIntegrable h volume)
    (H : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∫ x, (fderiv ℝ φ x (F x) + h x * φ x) = 0)
    (lw : LipschitzWith K w) (far : ∀ᶠ x in cocompact E, w x < ε)
    (up : ∀ᵐ x, ε < w x → fderiv ℝ w x ≠ 0 → 0 < fderiv ℝ w x (F x)) (src : ∀ᵐ x, ε < w x → 0 ≤ h x) (x : E) : w x ≤ ε := by
  have lc := cut_lipschitz lw ε
  have cc := cut_compact' far
  have h1 := test_lipschitz hF hh H lc cc
  have h2 := test_integrable hF hh lc cc
  have hpos : ∀ᵐ x, 0 ≤ fderiv ℝ (cut ε w) x (F x) ∧ 0 ≤ h x * cut ε w x := by
    filter_upwards [up, src] with x h3 h4
    rw [cut_fderiv lw.continuous]
    split_ifs with hx
    · refine ⟨?_, mul_nonneg (h4 hx) (cut_nonneg ε w x)⟩
      by_cases h5 : fderiv ℝ w x = 0
      · rw [h5]; simp
      · exact (h3 hx h5).le
    · refine ⟨by simp, ?_⟩
      rw [show cut ε w x = 0 from max_eq_right (by linarith [not_lt.mp hx]), mul_zero]
  have h3 := (integral_eq_zero_iff_of_nonneg_ae (hpos.mono fun x hx => add_nonneg hx.1 hx.2) h2).mp h1
  have h4 : cut ε w = 0 := by
    refine zero_of_no_slope lc cc ?_
    filter_upwards [up, hpos, h3] with x h5 h6 h7
    have h8 : fderiv ℝ (cut ε w) x (F x) = 0 := by
      have h9 : fderiv ℝ (cut ε w) x (F x) + h x * cut ε w x = 0 := h7
      linarith [h6.1, h6.2]
    rw [cut_fderiv lw.continuous] at h8 ⊢
    split_ifs with hx
    · rw [ite_eq_left hx] at h8
      by_contra h9
      exact (h5 hx h9).ne' h8
    · rfl
  have h5 := congrFun h4 x
  have h6 : w x - ε ≤ 0 := by rw [← show cut ε w x = 0 from h5]; exact le_max_left _ _
  linarith

section

variable [Nontrivial E] {a : E → E →L[ℝ] E} {m : E → ℝ} (ha : ∀ᵐ x, ∀ v, v ≠ 0 → 0 < ⟪a x v, v⟫_ℝ) (hm : ∀ᵐ x, 0 ≤ m x)
include ha hm

theorem rate_le {N₁ N₂ : E → ℝ} (h₁ : RateOn a m N₁) (h₂ : RateOn a m N₂) (x : E) : N₁ x ≤ N₂ x := by
  obtain ⟨K₁, l₁⟩ := h₁.lip
  obtain ⟨K₂, l₂⟩ := h₂.lip
  have lw : LipschitzWith (K₁ + K₂) fun x => N₁ x - N₂ x := l₁.sub l₂
  have hfar : Tendsto (fun x => N₁ x - N₂ x) (cocompact E) (𝓝 0) := by simpa using h₁.far.sub h₂.far
  have hF := h₁.flow.sub h₂.flow
  have hh := h₁.mass.sub h₂.mass
  have H : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ →
      ∫ x, (fderiv ℝ φ x ((fun x => a x (∇ N₁ x)) x - (fun x => a x (∇ N₂ x)) x)
        + ((fun x => m x * N₁ x) x - (fun x => m x * N₂ x) x) * φ x) = 0 := fun φ h3 h4 => by
    obtain ⟨K, hK⟩ := h3.lipschitzWith_of_hasCompactSupport h4 (by simp)
    have i1 := test_integrable h₁.flow h₁.mass hK h4
    have i2 := test_integrable h₂.flow h₂.mass hK h4
    have e1 := h₁.tested φ h3 h4
    have e2 := h₂.tested φ h3 h4
    simp only [inner_grad] at e1 e2
    have e3 := integral_sub i1 i2
    rw [e1, e2, sub_zero] at e3
    refine (integral_congr_ae (ae_of_all _ fun x => ?_)).trans e3
    simp only [map_sub]; ring
  refine le_of_forall_pos_le_add fun ε hε => ?_
  have h3 := stays_below (ε := ε) hF hh H lw (hfar.eventually (gt_mem_nhds hε)) ?_ ?_ x
  · linarith
  · filter_upwards [ha, l₁.ae_differentiableAt (μ := volume), l₂.ae_differentiableAt (μ := volume)] with x h4 h5 h6 _ h7
    have h8 : ∇ (fun x => N₁ x - N₂ x) x ≠ 0 := fun h => h7 (by rw [← norm_eq_zero, ← norm_grad, h, norm_zero])
    have h9 := h4 _ h8
    simp only [Pi.sub_apply]
    rw [← map_sub, ← grad_sub h5 h6, ← inner_grad]
    exact h9
  · filter_upwards [hm] with x h4 h5
    simp only [Pi.sub_apply]
    rw [← mul_sub]; exact mul_nonneg h4 (by linarith)

/-- **One rate on a slice of any shape.** With the rule two rates on the same slice are equal, whatever its singular points are. -/
theorem one_rate_any_shape {N₁ N₂ : E → ℝ} (h₁ : RateOn a m N₁) (h₂ : RateOn a m N₂) : N₁ = N₂ :=
  funext fun x => le_antisymm (rate_le ha hm h₁ h₂ x) (rate_le ha hm h₂ h₁ x)

/-- and it lies between zero and one -/
theorem rate_range_any_shape {N : E → ℝ} (h : RateOn a m N) (x : E) : 0 ≤ N x ∧ N x ≤ 1 := by
  obtain ⟨K, l⟩ := h.lip
  have H : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ →
      ∫ x, (fderiv ℝ φ x (a x (∇ N x)) + m x * N x * φ x) = 0 := fun φ h3 h4 => by
    simpa only [inner_grad] using h.tested φ h3 h4
  constructor
  · have ln : LipschitzWith K fun x => -N x := l.neg
    have h1 : -N x ≤ 0 := le_of_forall_pos_le_add fun ε hε => by
      have h3 := stays_below (ε := ε) (F := fun x => -a x (∇ N x)) (h := fun x => -(m x * N x)) h.flow.neg h.mass.neg
        (fun φ h3 h4 => by
          have h5 := H φ h3 h4
          rw [← neg_eq_zero, ← integral_neg] at h5
          refine (integral_congr_ae (ae_of_all _ fun x => ?_)).trans h5
          simp only [map_neg]; ring) ln (h.far.neg.eventually (gt_mem_nhds (by linarith))) ?_ ?_ x
      · linarith
      · filter_upwards [ha] with x h4 _ h7
        rw [fderiv_fun_neg] at h7 ⊢
        have h8 : ∇ N x ≠ 0 := fun h => h7 (by rw [neg_eq_zero, ← norm_eq_zero, ← norm_grad, h, norm_zero])
        have h9 := h4 _ h8
        rw [inner_grad] at h9
        simpa using h9
      · filter_upwards [hm] with x h4 h5
        nlinarith
    linarith
  · refine le_of_forall_pos_le_add fun ε hε => ?_
    have lw : LipschitzWith K fun x => N x - 1 := LipschitzWith.of_dist_le_mul fun x y => by
      rw [dist_sub_right]; exact l.dist_le_mul x y
    have h3 := stays_below (ε := ε) h.flow h.mass H lw
      ((by simpa using h.far.sub_const 1 : Tendsto (fun x => N x - 1) (cocompact E) (𝓝 0)).eventually (gt_mem_nhds hε)) ?_ ?_ x
    · linarith
    · filter_upwards [ha] with x h4 _ h7
      rw [fderiv_sub_const] at h7 ⊢
      have h8 : ∇ N x ≠ 0 := fun h => h7 (by rw [← norm_eq_zero, ← norm_grad, h, norm_zero])
      have h9 := h4 _ h8
      rwa [inner_grad] at h9
    · filter_upwards [hm] with x h4 h5
      exact mul_nonneg h4 (by linarith)

end

/-- the hypotheses can be met: on the flat slice without matter the rate is one -/
theorem flat_rateOn : RateOn (fun _ : E => ContinuousLinearMap.id ℝ E) (fun _ => 0) (fun _ => 1) := by
  have h : ∀ x : E, ∇ (fun _ : E => (1 : ℝ)) x = 0 := fun x => by rw [← norm_eq_zero, norm_grad, fderiv_const_apply, norm_zero]
  refine ⟨⟨0, LipschitzWith.const 1⟩, ?_, ?_, fun φ _ _ => ?_, tendsto_const_nhds⟩
  · simp only [h, map_zero]; exact locallyIntegrable_const 0
  · simp only [zero_mul]; exact locallyIntegrable_const 0
  · simp [h]

/-- **C4 (Lax and Milgram).** H a complete space with a product, B a bounded bilinear form on it with B(u, u) >= c abs(u)^2, c > 0. Then for
every bounded linear l there is exactly one u with B(u, phi) = l(phi) for all phi. This is abstract: which H and B belong to a given slice is
not worked out here. -/
theorem one_solution {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H] {B : H →L[ℝ] H →L[ℝ] ℝ}
    (hB : IsCoercive B) (l : H →L[ℝ] ℝ) : ∃! u : H, ∀ φ : H, B u φ = l φ := by
  have h1 : ∀ φ, ⟪(InnerProductSpace.toDual ℝ H).symm l, φ⟫_ℝ = l φ := fun φ => InnerProductSpace.toDual_symm_apply
  refine ⟨hB.continuousLinearEquivOfBilin.symm ((InnerProductSpace.toDual ℝ H).symm l), fun φ => ?_, fun u hu => ?_⟩
  · rw [← hB.continuousLinearEquivOfBilin_apply, ContinuousLinearEquiv.apply_symm_apply, h1]
  · rw [ContinuousLinearEquiv.eq_symm_apply]
    exact (hB.unique_continuousLinearEquivOfBilin fun w => by rw [h1, hu]).symm

end

end LCC24

#print axioms LCC24.stays_below
#print axioms LCC24.rate_le
#print axioms LCC24.one_rate_any_shape
#print axioms LCC24.rate_range_any_shape
#print axioms LCC24.flat_rateOn
#print axioms LCC24.one_solution
