import Gap

/-! Closure of a linear test class for the exact mixed integral.
The argument works directly with the integral, without a norm on its quotient. -/
noncomputable section
open MeasureTheory Filter Topology
namespace Astra63.Gap

variable {X E : Type*} [MeasurableSpace X] [NormedAddCommGroup E] [InnerProductSpace ℝ E]

def Adherent (K : SOB1.Coef) (μ : Measure X) (T : Submodule ℝ (X → E)) (q : X → E) :=
  ∀ ε > 0, ∃ z ∈ T, Integrable (distanceCost K z q) μ ∧ (∫ x, distanceCost K z q x ∂μ) < ε

namespace Adherent

variable {K : SOB1.Coef} {μ : Measure X} {T : Submodule ℝ (X → E)} {q r z : X → E}

private lemma double {a t s : ℝ} (ha : 0 < a) (ht : 0 ≤ t) (h : t ≤ 2*s) :
    split a t ≤ 8 * split a s := by
  unfold split
  rcases le_total (s^3/a) (s^2) with hs|hs
  · rw [min_eq_left hs]
    apply (min_le_left _ _).trans
    rw [← mul_div_assoc]
    exact div_le_div_of_nonneg_right (by linarith [pow_le_pow_left₀ ht h 3]) ha.le
  · rw [min_eq_right hs]
    exact (min_le_right _ _).trans (by nlinarith [pow_le_pow_left₀ ht h 2])

private lemma sum_bound {a t s w : ℝ} (ha : 0 < a) (ht : 0 ≤ t) (hs : 0 ≤ s) (hw : 0 ≤ w)
    (h : t ≤ s+w) : split a t ≤ 8 * (split a s + split a w) := by
  have h1 : 0 ≤ split a s := le_min (by positivity) (by positivity)
  have h2 : 0 ≤ split a w := le_min (by positivity) (by positivity)
  rcases le_total s w with hsw|hsw
  · linarith only [double ha ht (by linarith : t ≤ 2*w), h1]
  · linarith only [double ha ht (by linarith : t ≤ 2*s), h2]

omit [InnerProductSpace ℝ E] in
private lemma approx {b c d f : X → E} {ε : ℝ}
    (hq : AEStronglyMeasurable q μ) (hr : AEStronglyMeasurable r μ)
    (h : ∀ x, ‖q x - r x‖ ≤ ‖b x - c x‖ + ‖d x - f x‖)
    (i₁ : Integrable (distanceCost K b c) μ) (i₂ : Integrable (distanceCost K d f) μ)
    (h₁ : (∫ x, distanceCost K b c x ∂μ) < ε/16)
    (h₂ : (∫ x, distanceCost K d f x ∂μ) < ε/16) :
    Integrable (distanceCost K q r) μ ∧ (∫ x, distanceCost K q r x ∂μ) < ε := by
  have ha := K.a0_pos
  have hm : Continuous (fun v : E => split K.a0 ‖v‖) := by unfold split; fun_prop
  have hb (x : X) : distanceCost K q r x ≤ 8 * (distanceCost K b c x + distanceCost K d f x) :=
    sum_bound ha (norm_nonneg _) (norm_nonneg _) (norm_nonneg _) (h x)
  have ig := (i₁.add i₂).const_mul (8 : ℝ)
  have iq : Integrable (distanceCost K q r) μ := by
    apply ig.mono' (hm.comp_aestronglyMeasurable (hq.sub hr))
    refine Eventually.of_forall fun x => ?_
    change ‖distanceCost K q r x‖ ≤ _
    have h0 : 0 ≤ distanceCost K q r x := le_min (by positivity) (by positivity)
    rw [Real.norm_eq_abs,abs_of_nonneg h0]
    exact hb x
  refine ⟨iq,(integral_mono iq ig (fun x => hb x)).trans_lt ?_⟩
  simp only [Pi.add_apply, integral_const_mul, integral_add i₁ i₂]
  linarith

theorem of_mem (hz : z ∈ T) : Adherent K μ T z := by
  intro ε he
  refine ⟨z,hz,?_⟩
  have h : distanceCost K z z = 0 := by ext; simp [distanceCost,split]
  simp [h,he]

theorem add_test (h : Adherent K μ T q) (hz : z ∈ T) (t : ℝ) :
    Adherent K μ T (q + t • z) := by
  intro ε he
  obtain ⟨b,hb,ib,hε⟩ := h ε he
  refine ⟨b + t • z,T.add_mem hb (T.smul_mem t hz),?_⟩
  have heq : distanceCost K (b + t • z) (q + t • z) = distanceCost K b q := by
    ext
    simp [distanceCost]
  rw [heq]
  exact ⟨ib,hε⟩

theorem midpoint (h : Adherent K μ T q) (h' : Adherent K μ T r)
    (hT : ∀ z ∈ T, AEStronglyMeasurable z μ)
    (hq : AEStronglyMeasurable q μ) (hr : AEStronglyMeasurable r μ) :
    Adherent K μ T (mid q r) := by
  intro ε he
  obtain ⟨b,hb,ib,hb'⟩ := h (ε/16) (by positivity)
  obtain ⟨c,hc,ic,hc'⟩ := h' (ε/16) (by positivity)
  have hm : mid b c ∈ T := T.smul_mem (1/2 : ℝ) (T.add_mem hb hc)
  have hm' : AEStronglyMeasurable (mid q r) μ := (hq.add hr).const_smul (1/2 : ℝ)
  refine ⟨mid b c, hm, approx (hT _ hm) hm' ?_ ib ic hb' hc'⟩
  intro x
  unfold mid
  rw [← smul_sub,norm_smul,show b x + c x - (q x + r x) = b x - q x + (c x - r x) by abel]
  apply le_trans _ (norm_add_le _ _)
  exact mul_le_of_le_one_left (norm_nonneg _) (by norm_num)

theorem limit {u : ℕ → X → E} (h : ∀ i, Adherent K μ T (u i))
    (hT : ∀ z ∈ T, AEStronglyMeasurable z μ) (hq : AEStronglyMeasurable q μ)
    (hi : ∀ i, Integrable (distanceCost K (u i) q) μ)
    (ht : Tendsto (fun i => ∫ x, distanceCost K (u i) q x ∂μ) atTop (𝓝 0)) :
    Adherent K μ T q := by
  intro ε he
  have he' : 0 < ε/16 := by positivity
  obtain ⟨i,hε⟩ := (ht.eventually (gt_mem_nhds he')).exists
  obtain ⟨b,hb,ib,hb'⟩ := h i (ε/16) he'
  exact ⟨b,hb,approx (hT _ hb) hq (fun x => norm_sub_le_norm_sub_add_norm_sub _ _ _)
    ib (hi i) hb' hε⟩

#print axioms of_mem
#print axioms add_test
#print axioms midpoint
#print axioms limit
end Adherent
end Astra63.Gap
