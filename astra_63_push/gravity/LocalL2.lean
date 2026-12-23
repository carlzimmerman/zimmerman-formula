import Source
import Gap

/-! Recover strong local L² from the global mixed integral. The estimate
is local on every set of finite measure, including sets of measure zero. -/
noncomputable section
open MeasureTheory Filter Topology Spine4.S2b
namespace Astra63.Gap

lemma split_control {a δ t : ℝ} (ha : 0 < a) (hd : 0 < δ) (ht : 0 ≤ t) :
    t^2 ≤ δ^2 + (1+a/δ)*split a t := by
  have hc : 0 < 1+a/δ := by positivity
  by_cases h : t ≤ δ
  · have hn : 0 ≤ split a t := le_min (by positivity) (sq_nonneg t)
    exact (pow_le_pow_left₀ ht h 2).trans (le_add_of_nonneg_right (mul_nonneg hc.le hn))
  apply le_add_of_nonneg_of_le (sq_nonneg _)
  unfold split
  rw [mul_min_of_nonneg _ _ hc.le]
  apply le_min
  · calc
      t^2 ≤ (a/δ)*(t^3/a) := by
        field_simp
        nlinarith only [mul_le_mul_of_nonneg_right (le_of_not_ge h) (sq_nonneg t)]
      _ ≤ _ := mul_le_mul_of_nonneg_right (by linarith) (by positivity)
  · exact le_mul_of_one_le_left (sq_nonneg _) (le_add_of_nonneg_right (by positivity))

variable {X E : Type*} [MeasurableSpace X] [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {μ : Measure X} (K : SOB1.Coef) {p q : X → E} {S : Set X}

/-- The finite energy sector has square integrable corrections locally.
No local integrability of the background is needed for this conclusion. -/
theorem local_L2 (hs : μ S < ⊤) (hq : AEStronglyMeasurable q μ)
    (hi : Integrable (energy K p q) μ) : IntegrableOn (fun x => ‖q x‖^2) S μ := by
  have hs' : Integrable (fun _ => (1:ℝ)^2) (μ.restrict S) := integrableOn_const hs.ne
  have hE := (hi.restrict (s:=S)).const_mul (scale K)
  apply (hs'.add (hE.const_mul (1+K.a0/1))).mono'
    ((hq.restrict.norm).pow 2)
  refine Eventually.of_forall fun x => ?_
  have h0 : energy K p 0 x = 0 := by simp [energy,formBBregman]
  have hd := bound K p q 0 x
  simp only [distanceCost,Pi.zero_apply,sub_zero,h0] at hd
  have he := hd.trans (mul_le_mul_of_nonneg_left
    (show (energy K p q x + 0)/2 - energy K p (mid q 0) x ≤ energy K p q x by
      linarith [energy_nn K p q x,energy_nn K p (mid q 0) x]) (scale_pos K).le)
  change ‖‖q x‖^2‖ ≤ _
  rw [Real.norm_eq_abs,abs_of_nonneg (sq_nonneg _)]
  exact (split_control K.a0_pos (by norm_num : (0:ℝ) < 1) (norm_nonneg _)).trans
    (add_le_add le_rfl (mul_le_mul_of_nonneg_left he (by positivity [K.a0_pos])))

omit [InnerProductSpace ℝ E] in
theorem finite_L2_bound (hs : μ S < ⊤) (hp : AEStronglyMeasurable p μ)
    (hq : AEStronglyMeasurable q μ) (hi : Integrable (distanceCost K p q) μ)
    {δ : ℝ} (hd : 0 < δ) :
    IntegrableOn (fun x => ‖p x - q x‖^2) S μ ∧
    (∫ x in S, ‖p x - q x‖^2 ∂μ) ≤
      μ.real S * δ^2 + (1+K.a0/δ)*(∫ x, distanceCost K p q x ∂μ) := by
  have hc : Integrable (fun _ => δ^2) (μ.restrict S) := integrableOn_const hs.ne
  have hm := (hi.restrict (s:=S)).const_mul (1+K.a0/δ)
  have hij : Integrable (fun x => ‖p x - q x‖^2) (μ.restrict S) := by
    apply (hc.add hm).mono' (((hp.sub hq).restrict.norm).pow 2)
    refine Eventually.of_forall fun x => ?_
    change ‖‖p x - q x‖^2‖ ≤ _
    rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
    exact split_control K.a0_pos hd (norm_nonneg _)
  refine ⟨hij,?_⟩
  have h := integral_mono hij (hc.add hm)
    (fun x => split_control K.a0_pos hd (norm_nonneg (p x - q x)))
  simp only [Pi.add_apply] at h
  rw [integral_add hc hm, setIntegral_const, smul_eq_mul, integral_const_mul] at h
  apply h.trans
  apply add_le_add le_rfl
  apply mul_le_mul_of_nonneg_left _ (by positivity [K.a0_pos])
  apply setIntegral_le_integral hi
  refine Eventually.of_forall fun x => ?_
  change 0 ≤ split K.a0 ‖p x - q x‖
  exact le_min (by positivity [K.a0_pos]) (sq_nonneg _)

omit [InnerProductSpace ℝ E] in
theorem local_L2_limit {u : ℕ → X → E} (hs : μ S < ⊤)
    (hq : AEStronglyMeasurable q μ) (hu : ∀ i, AEStronglyMeasurable (u i) μ)
    (hi : ∀ i, Integrable (distanceCost K (u i) q) μ)
    (ht : Tendsto (fun i => ∫ x, distanceCost K (u i) q x ∂μ) atTop (𝓝 0)) :
    Tendsto (fun i => ∫ x in S, ‖u i x - q x‖^2 ∂μ) atTop (𝓝 0) := by
  apply tendsto_order.2
  constructor
  · intro a ha
    exact Eventually.of_forall fun _ => ha.trans_le (integral_nonneg fun _ => sq_nonneg _)
  intro b hb
  have hδ : Tendsto (fun δ : ℝ => μ.real S * δ^2) (𝓝[>] 0) (𝓝 0) := by
    simpa using (((tendsto_id (α:=ℝ) (x:=𝓝 0)).pow 2).const_mul (μ.real S)).mono_left
      (nhdsWithin_le_nhds (s:=Set.Ioi (0:ℝ)))
  obtain ⟨δ,hdb,hd⟩ := ((hδ.eventually (gt_mem_nhds hb)).and self_mem_nhdsWithin).exists
  have h' := (ht.const_mul (1+K.a0/δ)).const_add (μ.real S * δ^2)
  rw [mul_zero,add_zero] at h'
  filter_upwards [h'.eventually (gt_mem_nhds hdb)] with i hlt
  exact lt_of_le_of_lt (finite_L2_bound K hs (hu i) hq (hi i) hd).2 hlt

#print axioms local_L2
#print axioms local_L2_limit
end Astra63.Gap
