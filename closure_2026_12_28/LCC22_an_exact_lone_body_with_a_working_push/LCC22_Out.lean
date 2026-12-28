import LCC22_Statement
import LCC21_Null
/-! DISTANCE AND DIRECTION from the centre: their slopes, the sets that weigh nothing, and what may be summed although it grows like 1/r. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3
open LCC4 (HasD)

lemma far_eq (e : Event) : far e = √(e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2) := by
  unfold far place; rw [EuclideanSpace.norm_eq]; simp only [Real.norm_eq_abs, sq_abs, Fin.sum_univ_three]; rfl
lemma far_sq (e : Event) : far e ^ 2 = e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2 := by rw [far_eq, Real.sq_sqrt (by positivity)]
lemma place_c : Continuous place := by unfold place; fun_prop
lemma far_c : Continuous far := place_c.norm
lemma far_nn (e : Event) : 0 ≤ far e := norm_nonneg _
lemma out_at (e : Event) (i : Fin 3) : out e i = (far e)⁻¹ * e i.succ := rfl
lemma far_ge (e : Event) {k : Fin 4} (hk : k ≠ 0) : |e k| ≤ far e := by
  obtain ⟨i, rfl⟩ := Fin.exists_succ_eq_of_ne_zero hk
  exact PiLp.norm_apply_le (place e) i
lemma out_le (e : Event) (i : Fin 3) : |out e i| ≤ 1 := by
  rw [out_at, abs_mul, abs_inv, abs_of_nonneg (far_nn e)]
  rcases (far_nn e).eq_or_lt with h | h
  · rw [← h]; simp
  · rw [inv_mul_le_iff₀ h, mul_one]; exact far_ge e (Fin.succ_ne_zero i)
lemma out_sq {e : Event} (h : 0 < far e) : out e 0 ^ 2 + out e 1 ^ 2 + out e 2 ^ 2 = 1 := by
  simp only [out_at]; have := far_sq e
  show ((far e)⁻¹ * e 1) ^ 2 + ((far e)⁻¹ * e 2) ^ 2 + ((far e)⁻¹ * e 3) ^ 2 = 1
  field_simp; linarith
lemma out_ca {e : Event} (h : 0 < far e) : ContinuousAt out e := (far_c.continuousAt.inv₀ h.ne').smul place_c.continuousAt
lemma out_meas (i : Fin 3) : Measurable fun e => out e i := by simp only [out_at]; exact (far_c.measurable.inv).mul (measurable_pi_apply _)

/-! ### slopes -/
/-- the slope of the distance along each axis of space-time -/
noncomputable def tip (e : Event) (c : Fin 4) : ℝ := Fin.cases 0 (fun i : Fin 3 => out e i) c
lemma tip0 (e : Event) : tip e 0 = 0 := rfl
lemma tips (e : Event) (i : Fin 3) : tip e i.succ = out e i := rfl
lemma far_D {e : Event} (h : 0 < far e) (c : Fin 4) : HasD c far (tip e c) e := by
  have p : ∀ i : Fin 4, HasFDerivAt (fun e : Event => e i) (ContinuousLinearMap.proj i : Event →L[ℝ] ℝ) e := fun i => hasFDerivAt_apply i e
  have s : ∀ i : Fin 4, HasFDerivAt (fun e : Event => e i ^ 2) ((2 * e i) • (ContinuousLinearMap.proj i : Event →L[ℝ] ℝ)) e := fun i => by
    refine (((p i).fun_mul (p i)).congr_of_eventuallyEq (Eventually.of_forall fun z => sq (z i))).congr_fderiv ?_
    rw [two_mul, add_smul]
  have q := (((s 1).fun_add (s 2)).fun_add (s 3)).sqrt (by rw [← far_sq]; positivity)
  have f : far = fun e : Event => √(e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2) := funext far_eq
  have F := q; rw [← f] at F
  refine ⟨F.differentiableAt, ?_⟩
  unfold D; rw [F.fderiv]
  have s : √(e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2) = far e := (far_eq e).symm
  have h0 := h.ne'
  refine Fin.cases ?_ (fun i => ?_) c
  · simp [tip0]
  · rw [tips, out_at]
    fin_cases i <;> simp [s] <;> field_simp
lemma rad_D {G : ℝ → ℝ} {G' : ℝ} {e : Event} (h : 0 < far e) (hG : HasDerivAt G G' (far e)) (c : Fin 4) : HasD c (fun z => G (far z)) (G' * tip e c) e := by
  have a := far_D h c
  have b := hG.comp_hasFDerivAt e a.d.hasFDerivAt
  exact ⟨b.differentiableAt, by unfold D; rw [show fderiv ℝ (fun z => G (far z)) e = _ from b.fderiv]; show G' * D c far e = _; rw [a.v]⟩
lemma mul_D {F F' : Event → ℝ} {v v' : ℝ} {e : Event} {c : Fin 4} (h : HasD c F v e) (h' : HasD c F' v' e) : HasD c (fun z => F z * F' z) (v * F' e + F e * v') e :=
  ⟨h.d.fun_mul h'.d, by rw [← h.v, ← h'.v]; unfold D; rw [(h.d.hasFDerivAt.fun_mul h'.d.hasFDerivAt).fderiv]; simp; ring⟩
lemma out_D {e : Event} (h : 0 < far e) (c : Fin 4) (k : Fin 3) : HasD c (fun z => out z k) (((if c = k.succ then 1 else 0) - tip e c * out e k) / far e) e := by
  have a := rad_D h (hasDerivAt_inv h.ne') c
  have b : HasD c (fun z : Event => z k.succ) (if c = k.succ then 1 else 0) e := by
    refine ⟨by fun_prop, ?_⟩
    have p : HasFDerivAt (fun e : Event => e k.succ) (ContinuousLinearMap.proj k.succ : Event →L[ℝ] ℝ) e := hasFDerivAt_apply _ e
    unfold D; rw [p.fderiv]; simp [Pi.single_apply, eq_comm]
  have m := mul_D a b
  refine ⟨m.d, m.v.trans ?_⟩
  rw [out_at]; have := h.ne'; field_simp; ring

/-! ### what weighs nothing -/
/-- times and places are the events, with the same volume -/
noncomputable def cutup : (ℝ × Space) ≃ᵐ Event :=
  (MeasurableEquiv.prodCongr (MeasurableEquiv.refl ℝ) (MeasurableEquiv.toLp 2 (Fin 3 → ℝ)).symm).trans (MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm
lemma cutup_vol : MeasurePreserving cutup (volume.prod volume) volume := by
  have a : MeasurePreserving (MeasurableEquiv.toLp 2 (Fin 3 → ℝ)).symm (volume : Measure Space) volume := PiLp.volume_preserving_ofLp (Fin 3)
  exact (volume_preserving_piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm.comp ((MeasurePreserving.id (volume : Measure ℝ)).prod a)
lemma cutup_place (q : ℝ × Space) : place (cutup q) = q.2 := by ext i; rfl
lemma cutup_time (q : ℝ × Space) : cutup q 0 = q.1 := rfl
lemma cutup_far (q : ℝ × Space) : far (cutup q) = ‖q.2‖ := by unfold far; rw [cutup_place]
lemma thin {T : Set ℝ} (hT : T.Countable) : ∀ᵐ e : Event, far e ∉ T := by
  have s0 : volume {x : Space | ‖x‖ ∈ T} = 0 := by
    have : {x : Space | ‖x‖ ∈ T} = ⋃ v ∈ T, Metric.sphere (0 : Space) v := by ext x; simp
    rw [this]; exact (measure_biUnion_null_iff hT).2 fun v _ => Measure.addHaar_sphere _ _ _
  rw [ae_iff]
  have : {e : Event | ¬far e ∉ T} = {e | far e ∈ T} := by ext; simp
  have m : MeasurableSet {e : Event | far e ∈ T} := hT.measurableSet.preimage far_c.measurable
  rw [this, ← cutup_vol.measure_preimage m.nullMeasurableSet]
  have : cutup ⁻¹' {e | far e ∈ T} = univ ×ˢ {x : Space | ‖x‖ ∈ T} := by ext q; simp [cutup_far]
  rw [this, Measure.prod_prod, s0, mul_zero]
lemma far_pos_ae : ∀ᵐ e : Event, 0 < far e := by
  filter_upwards [thin (countable_singleton (0 : ℝ))] with e he
  exact lt_of_le_of_ne (far_nn e) fun q => he (by simp [← q])

/-! ### what may be summed -/
lemma inv_loc : LocallyIntegrable fun x : Space => ‖x‖⁻¹ := by
  refine locallyIntegrable_of_norm_le_rpow (C := 1) (α := 1) (by simp) (by simp) (ae_of_all _ fun x => ?_) (by fun_prop)
  rw [Real.rpow_neg_one, one_mul, norm_inv, norm_norm]
lemma inv_far (A : ℝ) : IntegrableOn (fun e : Event => (far e)⁻¹) {e | |e 0| ≤ A ∧ far e ≤ A} := by
  have m : MeasurableSet {e : Event | |e 0| ≤ A ∧ far e ≤ A} :=
    (measurableSet_le (continuous_apply (0 : Fin 4)).abs.measurable measurable_const : MeasurableSet {e : Event | |e 0| ≤ A}).inter (measurableSet_le far_c.measurable measurable_const)
  rw [← integrable_indicator_iff m, ← cutup_vol.integrable_comp_emb cutup.measurableEmbedding]
  have a : Integrable ((Icc (-A) A).indicator fun _ : ℝ => (1 : ℝ)) := (integrable_indicator_iff measurableSet_Icc).2 (integrableOn_const (by simp))
  have b : Integrable ((Metric.closedBall (0 : Space) A).indicator fun x => ‖x‖⁻¹) :=
    (integrable_indicator_iff measurableSet_closedBall).2 (inv_loc.integrableOn_isCompact (isCompact_closedBall _ _))
  refine (a.mul_prod b).congr (ae_of_all _ fun q => ?_)
  simp only [Function.comp, indicator_apply, mem_ofPred_eq, cutup_far, cutup_time, mem_Icc, abs_le]
  split_ifs <;> simp_all
lemma compact_room {K : Set Event} (cK : IsCompact K) : ∃ A : ℝ, 0 < A ∧ ∀ e ∈ K, |e 0| ≤ A ∧ far e ≤ A := by
  obtain ⟨A, hA⟩ := cK.exists_bound_of_continuousOn (f := fun e : Event => |e 0| + far e) ((continuous_apply 0).abs.add far_c).continuousOn
  refine ⟨|A| + 1, by positivity, fun e he => ?_⟩
  have := (le_abs_self _).trans ((hA e he).trans (le_abs_self A)); have := far_nn e; have := abs_nonneg (e 0)
  constructor <;> linarith
lemma tame {F : Event → ℝ} (mF : AEStronglyMeasurable F) {K : Set Event} (cK : IsCompact K) (F0 : ∀ e ∉ K, F e = 0) {C : ℝ} (hC : ∀ᵐ e, e ∈ K → |F e| ≤ C * (1 + (far e)⁻¹)) : Integrable F := by
  obtain ⟨A, -, hA⟩ := compact_room cK
  have i : IntegrableOn (fun e : Event => C * (1 + (far e)⁻¹)) K := ((integrableOn_const cK.measure_lt_top.ne).add ((inv_far A).mono_set hA)).const_mul C
  refine ((integrable_indicator_iff cK.measurableSet).2 i).mono' mF ?_
  filter_upwards [hC] with e he
  by_cases h : e ∈ K
  · rw [indicator_of_mem h, Real.norm_eq_abs]; exact he h
  · rw [indicator_of_notMem h, F0 e h, norm_zero]
end LCC22
