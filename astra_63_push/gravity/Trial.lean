import Source
import Domain

/-! The domain consists of finite-energy corrections approximable by test
fields. The background need not have finite energy. -/
noncomputable section
open MeasureTheory Filter Topology Spine4.S2b
namespace Astra63.Gap
variable {X E : Type*} [MeasurableSpace X] [NormedAddCommGroup E] [InnerProductSpace ℝ E]

structure Trial (K : SOB1.Coef) (μ : Measure X) (T : Submodule ℝ (X → E)) (p q : X → E) : Prop where
  meas : AEStronglyMeasurable q μ
  approx : Adherent K μ T q
  finite : Integrable (energy K p q) μ

def Minimizer (K : SOB1.Coef) (μ : Measure X) (T : Submodule ℝ (X → E)) (p H q : X → E) :=
  Trial K μ T p q ∧ ∀ r, Trial K μ T p r → obj K μ p H q ≤ obj K μ p H r

variable {μ : Measure X} {K : SOB1.Coef} {T : Submodule ℝ (X → E)} {p q r H : X → E}

lemma Trial.zero : Trial K μ T p 0 := by
  refine ⟨aestronglyMeasurable_zero,Adherent.of_mem T.zero_mem,?_⟩
  have he : energy K p 0 = 0 := by ext; simp [energy,formBBregman]
  rw [he]
  exact integrable_zero _ _ _

lemma Trial.midpoint (hq : Trial K μ T p q) (hr : Trial K μ T p r)
    (hp : AEStronglyMeasurable p μ) (hT : ∀ z ∈ T, AEStronglyMeasurable z μ) :
    Trial K μ T p (mid q r) :=
  ⟨(hq.meas.add hr.meas).const_smul (1/2 : ℝ),
    hq.approx.midpoint hr.approx hT hq.meas hr.meas,
    (integrated K hp hq.meas hr.meas hq.finite hr.finite).1⟩

lemma mid_obj (hq : Trial K μ T p q) (hr : Trial K μ T p r) (hh : Source μ H) :
    obj K μ p H (mid q r) = (∫ x, energy K p (mid q r) x ∂μ) -
      ((∫ x, inner ℝ (H x) (q x) ∂μ) + (∫ x, inner ℝ (H x) (r x) ∂μ))/2 := by
  unfold obj mid
  simp only [inner_smul_right,inner_add_right,integral_const_mul,
    integral_add (pairing_int K hh hq.meas hq.finite) (pairing_int K hh hr.meas hr.finite)]
  ring

/-- A minimizing sequence exists without assuming a priori coercivity
of the shifted flux as a map from the entire space into its dual. -/
theorem minimizing_seq (K : SOB1.Coef) (T : Submodule ℝ (X → E)) (p : X → E) (hh : Source μ H) :
    ∃ (b : ℝ) (u : ℕ → X → E), (∀ r, Trial K μ T p r → b ≤ obj K μ p H r) ∧
      (∀ i, Trial K μ T p (u i)) ∧ Tendsto (fun i => obj K μ p H (u i)) atTop (𝓝 b) := by
  let S : Set ℝ := {v | ∃ r, Trial K μ T p r ∧ obj K μ p H r = v}
  have ne : S.Nonempty := ⟨_,0,Trial.zero,rfl⟩
  have bb : BddBelow S := by
    refine ⟨-(∫ x, guardCost K H x ∂μ),?_⟩
    rintro v ⟨r,hr,rfl⟩
    have h : 0 ≤ ∫ x, shifted K p H r x ∂μ :=
      integral_nonneg fun x => (div_nonneg (energy_nn K p r x) (by norm_num : (0:ℝ) ≤ 2)).trans (shifted_bound K p r H x)
    rw [(shifted_int K hh hr.meas hr.finite).2] at h
    linarith
  obtain ⟨v,_,hv,hm⟩ := exists_seq_tendsto_sInf ne bb
  change ∀ i, ∃ r, Trial K μ T p r ∧ obj K μ p H r = v i at hm
  choose u hu eq using hm
  exact ⟨sInf S,u,fun r hr => csInf_le bb ⟨r,hr,rfl⟩,hu,hv.congr (fun i => (eq i).symm)⟩

theorem Minimizer.unique (hq : Minimizer K μ T p H q) (hr : Minimizer K μ T p H r)
    (hp : AEStronglyMeasurable p μ) (hh : Source μ H)
    (hT : ∀ z ∈ T, AEStronglyMeasurable z μ) : q =ᵐ[μ] r := by
  have hm := hq.2 _ (hq.1.midpoint hr.1 hp hT)
  have h' := hr.2 _ hq.1
  rw [mid_obj hq.1 hr.1 hh] at hm
  unfold obj at hm h'
  obtain ⟨_,hd,hg⟩ := integrated K hp hq.1.meas hr.1.meas hq.1.finite hr.1.finite
  have hle : (∫ x, distanceCost K q r x ∂μ) ≤ 0 :=
    hg.trans (mul_nonpos_of_nonneg_of_nonpos (scale_pos K).le (by linarith only [hm,h']))
  have hn (x : X) : 0 ≤ distanceCost K q r x := by
    unfold distanceCost split
    exact le_min (by positivity [K.a0_pos]) (by positivity)
  have hz := (integral_eq_zero_iff_of_nonneg_ae (Eventually.of_forall hn) hd).mp
    (le_antisymm hle (integral_nonneg hn))
  filter_upwards [hz] with x hx
  by_contra h
  have hp' := norm_pos_iff.mpr (sub_ne_zero.mpr h)
  have hl : 0 < distanceCost K q r x := by
    unfold distanceCost split
    exact lt_min (by positivity [K.a0_pos]) (by positivity)
  exact hl.ne' hx

#print axioms minimizing_seq
#print axioms Minimizer.unique
end Astra63.Gap
