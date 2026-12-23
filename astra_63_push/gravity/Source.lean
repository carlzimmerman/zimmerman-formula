import Gap

/-! Direct minimization with a linear divergence source H. For H in L¹ ∩ L²
an explicit integrable correction makes the entire objective nonnegative.
This gives a finite lower bound and permits a single application of Fatou. -/
noncomputable section
open MeasureTheory Filter Topology Spine4.S2b
namespace Astra63.Gap
variable {X E : Type*} [MeasurableSpace X] [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {μ : Measure X} (K : SOB1.Coef) {p q H z : X → E}

structure Source (μ : Measure X) (H : X → E) : Prop where
  measurable : AEStronglyMeasurable H μ
  first : Integrable (fun x => ‖H x‖) μ
  second : Integrable (fun x => ‖H x‖^2) μ

def guardCost (H : X → E) (x : X) := K.a0*‖H x‖ + scale K * ‖H x‖^2
def obj (μ : Measure X) (p H q : X → E) :=
  (∫ x, energy K p q x ∂μ) - (∫ x, inner ℝ (H x) (q x) ∂μ)
def shifted (p H q : X → E) (x : X) :=
  energy K p q x - inner ℝ (H x) (q x) + guardCost K H x

omit [InnerProductSpace ℝ E] in
lemma guard_int (h : Source μ H) : Integrable (guardCost K H) μ :=
  (h.first.const_mul K.a0).add (h.second.const_mul (scale K))

lemma energy_meas (hp : AEStronglyMeasurable p μ) (hq : AEStronglyMeasurable q μ) :
    AEStronglyMeasurable (energy K p q) μ := by
  have hb : Continuous (fun z : E × E => formBBregman K z.1 z.2) :=
    ((K.Pf_continuous.comp (continuous_fst.add continuous_snd)).sub
      (K.Pf_continuous.comp continuous_fst)).sub ((K.Df_continuous.comp continuous_fst).inner continuous_snd)
  have hm := hb.comp_aestronglyMeasurable (hp.prodMk hq)
  exact hm

omit [MeasurableSpace X] in
lemma energy_nn (p q : X → E) (x : X) : 0 ≤ energy K p q x :=
  le_trans (by positivity [K.a0_pos,K.c_pos]) (formB_bregman_lower K (p x) (q x))

omit [MeasurableSpace X] in
lemma absorption (p q H : X → E) (x : X) :
    ‖H x‖ * ‖q x‖ ≤ energy K p q x / 2 + guardCost K H x := by
  have hs := scale_pos K
  have ha := K.a0_pos
  have hn := energy_nn K p q x
  unfold guardCost
  rcases le_total ‖q x‖ K.a0 with h|h
  · nlinarith [mul_le_mul_of_nonneg_left h (norm_nonneg (H x)),
      mul_nonneg hs.le (sq_nonneg ‖H x‖)]
  have ht : ‖q x‖^2 ≤ scale K * energy K p q x := by
    have h0 : energy K p 0 x = 0 := by simp [energy,formBBregman]
    have hd := bound K p q 0 x
    have hh : ‖q x‖^2 ≤ ‖q x‖^3 / K.a0 := by
      rw [le_div_iff₀ ha]
      nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg ‖q x‖)]
    simp only [distanceCost,Pi.zero_apply,sub_zero,split,min_eq_right hh,h0] at hd
    exact hd.trans (mul_le_mul_of_nonneg_left (by linarith [energy_nn K p (mid q 0) x]) hs.le)
  have htmp : ‖H x‖ * ‖q x‖ ≤ energy K p q x / 2 + scale K * ‖H x‖^2 := by
    apply (mul_le_mul_iff_right₀ hs).mp
    nlinarith only [ht,sq_nonneg (scale K * ‖H x‖ - ‖q x‖),sq_nonneg (scale K * ‖H x‖)]
  linarith [mul_nonneg ha.le (norm_nonneg (H x))]

omit [MeasurableSpace X] in
lemma shifted_bound (p q H : X → E) (x : X) :
    energy K p q x / 2 ≤ shifted K p H q x := by
  unfold shifted
  linarith [absorption K p q H x,real_inner_le_norm (H x) (q x)]

lemma norm_product (h : Source μ H) (hq : AEStronglyMeasurable q μ)
    (hi : Integrable (energy K p q) μ) : Integrable (fun x => ‖H x‖ * ‖q x‖) μ := by
  apply ((hi.div_const 2).add (guard_int K h)).mono' (h.measurable.norm.mul hq.norm)
  exact Eventually.of_forall fun x => by
    change ‖‖H x‖ * ‖q x‖‖ ≤ _
    rw [Real.norm_eq_abs,abs_of_nonneg (by positivity)]
    exact absorption K p q H x

lemma pairing_int (h : Source μ H) (hq : AEStronglyMeasurable q μ)
    (hi : Integrable (energy K p q) μ) : Integrable (fun x => inner ℝ (H x) (q x)) μ :=
  (norm_product K h hq hi).mono' (h.measurable.inner hq)
    (Eventually.of_forall fun x => norm_inner_le_norm (H x) (q x))

lemma shifted_int (h : Source μ H) (hq : AEStronglyMeasurable q μ)
    (hi : Integrable (energy K p q) μ) :
    Integrable (shifted K p H q) μ ∧
    (∫ x, shifted K p H q x ∂μ) = obj K μ p H q + ∫ x, guardCost K H x ∂μ := by
  have ii := pairing_int K h hq hi
  have sub : Integrable (fun x => energy K p q x - inner ℝ (H x) (q x)) μ := hi.sub ii
  refine ⟨sub.add (guard_int K h),?_⟩
  unfold shifted obj
  rw [integral_add sub (guard_int K h),integral_sub hi ii]

#print axioms absorption
#print axioms shifted_int
end Astra63.Gap
