import LCC14_Reg
import LCC14_Flat
/-! Functions of space and time that fade with distance, and their sums over slices. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
set_option linter.unusedSectionVars false

/-! ### a slice times time -/
/-- times and places are the events, with the same volume -/
noncomputable def cutup : (ℝ × Space) ≃ᵐ Event :=
  (MeasurableEquiv.prodCongr (MeasurableEquiv.refl ℝ) (MeasurableEquiv.toLp 2 (Fin 3 → ℝ)).symm).trans (MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm
lemma cutup_eq (q : ℝ × Space) : cutup q = pt q.1 q.2 := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c <;> rfl
lemma cutup_vol : MeasurePreserving cutup (volume.prod volume) volume := by
  have a : MeasurePreserving (MeasurableEquiv.toLp 2 (Fin 3 → ℝ)).symm (volume : Measure Space) volume := PiLp.volume_preserving_ofLp (Fin 3)
  have b := (MeasurePreserving.id (volume : Measure ℝ)).prod a
  exact (volume_preserving_piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm.comp b
lemma sum_cut (F : Event → ℝ) : ∫ e, F e = ∫ q : ℝ × Space, F (pt q.1 q.2) := by
  rw [← cutup_vol.integral_comp cutup.measurableEmbedding]; simp only [cutup_eq]; rfl
lemma int_cut {F : Event → ℝ} : Integrable F ↔ Integrable fun q : ℝ × Space => F (pt q.1 q.2) := by
  rw [← cutup_vol.integrable_comp_emb cutup.measurableEmbedding]
  have : F ∘ cutup = fun q : ℝ × Space => F (pt q.1 q.2) := by funext q; simp only [Function.comp, cutup_eq]
  rw [this]; rfl

/-! ### what fades -/
/-- F can be measured and changes smoothly with time off Z, and fades there as 1/r^m, evenly on closed stretches of J -/
structure De (Z : Set Space) (J : Set ℝ) (m : ℕ) (F : Event → ℝ) : Prop where
  meas : Measurable fun e : {e : Event // e 0 ∈ J ∧ place e ∉ Z} => F e
  time : ∀ x ∉ Z, ContinuousOn (fun t => F (pt t x)) J
  bd : ∀ t t', Icc t t' ⊆ J → ∃ B, 0 ≤ B ∧ ∀ e, e 0 ∈ Icc t t' → place e ∉ Z → |F e| ≤ B / (1 + ‖place e‖) ^ m
variable {Z : Set Space} {J : Set ℝ} {m m' : ℕ} {F F' : Event → ℝ} {t : ℝ}
lemma one_far (x : Space) : 0 < 1 + ‖x‖ := by positivity
namespace De
lemma congr (h : De Z J m F) (e : ∀ e, e 0 ∈ J → place e ∉ Z → F' e = F e) : De Z J m F' where
  meas := by have : (fun e : {e : Event // e 0 ∈ J ∧ place e ∉ Z} => F' e) = fun e : {e : Event // e 0 ∈ J ∧ place e ∉ Z} => F e := funext fun p => e p.1 p.2.1 p.2.2
             rw [this]; exact h.meas
  time x hx := (h.time x hx).congr fun t ht => e _ ht (by rwa [place_pt])
  bd t t' ht := by obtain ⟨B, B0, k⟩ := h.bd t t' ht; exact ⟨B, B0, fun p hp hz => by rw [e p (ht hp) hz]; exact k p hp hz⟩
lemma mul (h : De Z J m F) (h' : De Z J m' F') : De Z J (m + m') fun e => F e * F' e where
  meas := h.meas.mul h'.meas
  time x hx := (h.time x hx).mul (h'.time x hx)
  bd t t' ht := by
    obtain ⟨B, B0, k⟩ := h.bd t t' ht; obtain ⟨B', B0', k'⟩ := h'.bd t t' ht
    refine ⟨B * B', by positivity, fun p hp hz => ?_⟩
    rw [abs_mul, pow_add, mul_div_mul_comm]; exact mul_le_mul (k p hp hz) (k' p hp hz) (abs_nonneg _) (by positivity)
lemma mono (h : De Z J m F) (l : m' ≤ m) : De Z J m' F where
  meas := h.meas
  time := h.time
  bd t t' ht := by
    obtain ⟨B, B0, k⟩ := h.bd t t' ht
    refine ⟨B, B0, fun p hp hz => (k p hp hz).trans ?_⟩
    have := one_far (place p)
    exact div_le_div_of_nonneg_left B0 (by positivity) (pow_le_pow_right₀ (by linarith [norm_nonneg (place p)]) l)
lemma add (h : De Z J m F) (h' : De Z J m F') : De Z J m fun e => F e + F' e where
  meas := h.meas.add h'.meas
  time x hx := (h.time x hx).add (h'.time x hx)
  bd t t' ht := by
    obtain ⟨B, B0, k⟩ := h.bd t t' ht; obtain ⟨B', B0', k'⟩ := h'.bd t t' ht
    exact ⟨B + B', by positivity, fun p hp hz => (abs_add_le _ _).trans (by rw [add_div]; exact add_le_add (k p hp hz) (k' p hp hz))⟩
lemma cmul (c : ℝ) (h : De Z J m F) : De Z J m fun e => c * F e where
  meas := h.meas.const_mul c
  time x hx := continuousOn_const.mul (h.time x hx)
  bd t t' ht := by
    obtain ⟨B, B0, k⟩ := h.bd t t' ht
    exact ⟨|c| * B, by positivity, fun p hp hz => by rw [abs_mul, mul_div_assoc]; exact mul_le_mul_of_nonneg_left (k p hp hz) (abs_nonneg _)⟩
lemma sub (h : De Z J m F) (h' : De Z J m F') : De Z J m fun e => F e - F' e := (h.add (h'.cmul (-1))).congr fun _ _ _ => by ring
lemma neg (h : De Z J m F) : De Z J m fun e => -F e := (h.cmul (-1)).congr fun _ _ _ => by ring
lemma zero : De Z J m fun _ => 0 := ⟨measurable_const, fun _ _ => continuousOn_const, fun _ _ _ => ⟨0, le_rfl, fun _ _ _ => by simp⟩⟩
lemma const (c : ℝ) : De Z J 0 fun _ => c := ⟨measurable_const, fun _ _ => continuousOn_const, fun _ _ _ => ⟨|c|, abs_nonneg _, fun _ _ _ => by simp⟩⟩
lemma sum {ι : Type*} (s : Finset ι) {F : ι → Event → ℝ} (h : ∀ i, De Z J m (F i)) : De Z J m fun e => ∑ i ∈ s, F i e := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using zero
  | insert i s hi ih => simp only [Finset.sum_insert hi]; exact (h i).add ih
lemma pow (h : De Z J 0 F) (n : ℕ) : De Z J 0 fun e => F e ^ n := by
  induction n with
  | zero => simpa using const 1
  | succ n ih => simp only [pow_succ]; exact ih.mul h
/-- a function of place -/
lemma plc {F : Space → ℝ} (hm : Measurable F) {B : ℝ} (h : ∀ x ∉ Z, |F x| ≤ B / (1 + ‖x‖) ^ m) : De Z J m fun e => F (place e) where
  meas := hm.comp (place_cd.continuous.measurable.comp measurable_subtype_coe)
  time x _ := by simp only [place_pt]; exact continuousOn_const
  bd _ _ _ := ⟨|B|, abs_nonneg _, fun p _ hz => (h _ hz).trans (by have := one_far (place p); gcongr; exact le_abs_self B)⟩
/-- a function that is smooth off Z -/
lemma of (h : ∀ e, e 0 ∈ J → place e ∉ Z → ContinuousAt F e) (hb : ∀ t t', Icc t t' ⊆ J → ∃ B, 0 ≤ B ∧ ∀ e, e 0 ∈ Icc t t' → place e ∉ Z → |F e| ≤ B / (1 + ‖place e‖) ^ m) : De Z J m F where
  meas := (continuous_iff_continuousAt.2 fun p => (h p.1 p.2.1 p.2.2).comp continuous_subtype_val.continuousAt).measurable
  time x hx t ht := ((h (pt t x) ht (by rwa [place_pt])).comp (f := fun t => pt t x) (by
    have : Continuous fun t : ℝ => pt t x := pt_cd.continuous.comp (by fun_prop : Continuous fun t : ℝ => (t, x))
    exact this.continuousAt)).continuousWithinAt
  bd := hb

lemma slice_meas (h : De Z J m F) (cZ : IsClosed Z) (oJ : IsOpen J) (nZ : volume Z = 0) (ht : t ∈ J) : AEStronglyMeasurable fun x : Space => F (pt t x) := by
  have o : MeasurableSet Zᶜ := cZ.isOpen_compl.measurableSet
  have a : AEMeasurable (fun x : Space => F (pt t x)) (volume.restrict Zᶜ) := by
    have c : Continuous fun x : Space => pt t x := pt_cd.continuous.comp (by fun_prop : Continuous fun x : Space => (t, x))
    have φ : Measurable fun x : (Zᶜ : Set Space) => (⟨pt t x, ht, by rw [place_pt]; exact x.2⟩ : {e : Event // e 0 ∈ J ∧ place e ∉ Z}) := (c.measurable.comp measurable_subtype_coe).subtype_mk
    have g : Measurable fun x : (Zᶜ : Set Space) => F (pt t x) := h.meas.comp φ
    exact (aemeasurable_restrict_iff_comap_subtype o).2 g.aemeasurable
  rw [Measure.restrict_eq_self_of_ae_mem (show ∀ᵐ x : Space, x ∈ Zᶜ from by rw [ae_iff]; simpa using nZ)] at a
  exact a.aestronglyMeasurable
section
variable (h : De Z J m F) (cZ : IsClosed Z) (oJ : IsOpen J) (nZ : volume Z = 0)
include h cZ oJ nZ
lemma off : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using nZ
/-- it has a sum over every slice -/
lemma int (h4 : 4 ≤ m) (ht : t ∈ J) : Integrable fun x : Space => F (pt t x) := by
  obtain ⟨B, _, k⟩ := (h.mono h4).bd t t (by simpa using ht)
  exact far_int (h.slice_meas cZ oJ nZ ht) ((off h cZ oJ nZ).mono fun x hx => by have := k (pt t x) (by simp [pt_time]) (by rwa [place_pt]); rwa [place_pt] at this)
/-- which changes without jumps in time -/
lemma cont (h4 : 4 ≤ m) : ContinuousOn (fun t => ∫ x : Space, F (pt t x)) J := by
  intro t ht
  obtain ⟨δ, d0, hδ⟩ := Metric.isOpen_iff.1 oJ t ht
  have sub : Icc (t - δ / 2) (t + δ / 2) ⊆ J := fun s hs => hδ (by rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [hs.1, hs.2])
  obtain ⟨B, _, k⟩ := (h.mono h4).bd _ _ sub
  have nb : Icc (t - δ / 2) (t + δ / 2) ∈ 𝓝 t := Icc_mem_nhds (by linarith) (by linarith)
  refine ContinuousAt.continuousWithinAt ?_
  refine tendsto_integral_filter_of_dominated_convergence (fun x => B * (1 + ‖x‖) ^ (-(4 : ℝ))) ?_ ?_ ((integrable_one_add_norm (by simp; norm_num)).const_mul B) ?_
  · filter_upwards [nb] with s hs; exact h.slice_meas cZ oJ nZ (sub hs)
  · filter_upwards [nb] with s hs
    refine (off h cZ oJ nZ).mono fun x hx => ?_
    have := k (pt s x) hs (by rwa [place_pt]); rw [place_pt] at this
    rw [Real.norm_eq_abs, Real.rpow_neg (one_far x).le, show (4 : ℝ) = ((4 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]; exact this
  · exact (off h cZ oJ nZ).mono fun x hx => (h.time x hx).continuousAt (oJ.mem_nhds ht)
/-- the sum over space and time is the sum over times of the sums over slices -/
lemma fub (h4 : 4 ≤ m) {T : ℝ → ℝ} (cT : Continuous T) (sT : HasCompactSupport T) (jT : tsupport T ⊆ J) (oc : J.OrdConnected) :
    Integrable (fun e => T (e 0) * F e) ∧ ∫ e, T (e 0) * F e = ∫ t, T t * ∫ x : Space, F (pt t x) := by
  have I : Integrable fun q : ℝ × Space => T q.1 * F (pt q.1 q.2) := by
    -- a closed stretch that holds T
    rcases (tsupport T).eq_empty_or_nonempty with em | ne
    · have : T = 0 := tsupport_eq_empty_iff.1 em
      simp [this]
    obtain ⟨a, ha⟩ := sT.isCompact.exists_isLeast ne; obtain ⟨b, hb⟩ := sT.isCompact.exists_isGreatest ne
    have ab : Icc a b ⊆ J := oc.out (jT ha.1) (jT hb.1)
    obtain ⟨B, B0, k⟩ := (h.mono h4).bd a b ab
    obtain ⟨M, hM⟩ := sT.exists_bound_of_continuous cT
    have nz : ∀ᵐ q : ℝ × Space, q.2 ∉ Z := Measure.quasiMeasurePreserving_snd.ae (off h cZ oJ nZ)
    have dom : Integrable fun q : ℝ × Space => ((Icc a b).indicator (fun _ => M) q.1) * (B * (1 + ‖q.2‖) ^ (-(4 : ℝ))) :=
      Integrable.mul_prod (f := (Icc a b).indicator fun _ => M) (g := fun x : Space => B * (1 + ‖x‖) ^ (-(4 : ℝ))) ((integrable_indicator_iff measurableSet_Icc).2 (integrableOn_const (by simp))) ((integrable_one_add_norm (by simp; norm_num)).const_mul B)
    refine dom.mono' ?_ ?_
    · -- measurable
      have o : MeasurableSet {q : ℝ × Space | q.1 ∈ J ∧ q.2 ∉ Z} := (oJ.measurableSet.preimage measurable_fst).inter ((cZ.isOpen_compl.measurableSet).preimage measurable_snd)
      have φ : Measurable fun q : {q : ℝ × Space // q.1 ∈ J ∧ q.2 ∉ Z} => (⟨pt q.1.1 q.1.2, q.2.1, by rw [place_pt]; exact q.2.2⟩ : {e : Event // e 0 ∈ J ∧ place e ∉ Z}) := (pt_cd.continuous.measurable.comp measurable_subtype_coe).subtype_mk
      have g1 : Measurable fun q : {q : ℝ × Space // q.1 ∈ J ∧ q.2 ∉ Z} => F (pt q.1.1 q.1.2) := h.meas.comp φ
      have g : Measurable fun q : {q : ℝ × Space // q.1 ∈ J ∧ q.2 ∉ Z} => T q.1.1 * F (pt q.1.1 q.1.2) := (cT.measurable.comp (measurable_fst.comp measurable_subtype_coe)).mul g1
      have a1 : AEMeasurable (fun q : ℝ × Space => T q.1 * F (pt q.1 q.2)) (volume.restrict {q : ℝ × Space | q.1 ∈ J ∧ q.2 ∉ Z}) := (aemeasurable_restrict_iff_comap_subtype o).2 g.aemeasurable
      have a2 : AEMeasurable ({q : ℝ × Space | q.1 ∈ J ∧ q.2 ∉ Z}.indicator fun q : ℝ × Space => T q.1 * F (pt q.1 q.2)) := (aemeasurable_indicator_iff o).2 a1
      refine (a2.congr (nz.mono fun q hq => ?_)).aestronglyMeasurable
      by_cases hJ : q.1 ∈ J
      · exact indicator_of_mem (show q ∈ {q : ℝ × Space | q.1 ∈ J ∧ q.2 ∉ Z} from ⟨hJ, hq⟩) _
      · rw [indicator_of_notMem fun k : q ∈ {q : ℝ × Space | q.1 ∈ J ∧ q.2 ∉ Z} => hJ k.1, image_eq_zero_of_notMem_tsupport fun k => hJ (jT k), zero_mul]
    · refine nz.mono fun q hq => ?_
      by_cases hI : q.1 ∈ Icc a b
      · rw [indicator_of_mem hI, norm_mul]
        have := k (pt q.1 q.2) hI (by rwa [place_pt]); rw [place_pt] at this
        rw [Real.rpow_neg (one_far q.2).le, show (4 : ℝ) = ((4 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
        exact mul_le_mul (hM _) this (norm_nonneg _) ((norm_nonneg _).trans (hM 0))
      · have : T q.1 = 0 := image_eq_zero_of_notMem_tsupport fun k => hI ⟨ha.2 k, hb.2 k⟩
        rw [this, indicator_of_notMem hI]; simp
  refine ⟨int_cut.2 I, ?_⟩
  rw [sum_cut]; change ∫ q : ℝ × Space, T q.1 * F (pt q.1 q.2) ∂(volume.prod volume) = _
  rw [integral_prod _ I]; exact integral_congr_ae (.of_forall fun t => integral_const_mul (T t) fun x : Space => F (pt t x))
end
end De

/-! ### what sums to nothing against every function of time -/
lemma still0 (oJ : IsOpen J) {g : ℝ → ℝ} (cg : ContinuousOn g J) (h : ∀ T : ℝ → ℝ, ContDiff ℝ ∞ T → HasCompactSupport T → tsupport T ⊆ J → ∫ t, T t * g t = 0) : ∀ t ∈ J, g t = 0 := by
  have a := oJ.ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := volume) (f := g) (cg.locallyIntegrableOn oJ.measurableSet) fun T c s j => by simpa only [smul_eq_mul] using h T c s j
  have b : g =ᵐ[volume.restrict J] fun _ => 0 := (ae_restrict_iff' oJ.measurableSet).2 a
  exact Measure.eqOn_open_of_ae_eq b oJ cg continuousOn_const
/-- and against every slope of one -/
lemma still1 (oJ : IsOpen J) (oc : J.OrdConnected) {g : ℝ → ℝ} (cg : ContinuousOn g J) (h : ∀ T : ℝ → ℝ, ContDiff ℝ ∞ T → HasCompactSupport T → tsupport T ⊆ J → ∫ t, deriv T t * g t = 0) : ∀ t ∈ J, ∀ t' ∈ J, g t = g t' := by
  intro t0 h0
  obtain ⟨δ, d0, hδ⟩ := Metric.isOpen_iff.1 oJ t0 h0
  let φ0 : ContDiffBump t0 := ⟨δ / 4, δ / 2, by positivity, by linarith⟩
  set φ : ℝ → ℝ := φ0.normed volume with hφ
  have cφ : ContDiff ℝ ∞ φ := φ0.contDiff_normed
  have sφ : tsupport φ ⊆ J := by rw [hφ, φ0.tsupport_normed_eq]; exact (Metric.closedBall_subset_ball (by change δ / 2 < δ; linarith)).trans hδ
  have kφ : HasCompactSupport φ := φ0.hasCompactSupport_normed
  have iφ : ∫ t, φ t = 1 := φ0.integral_normed
  have gi : ∀ {ψ : ℝ → ℝ}, Continuous ψ → HasCompactSupport ψ → tsupport ψ ⊆ J → Integrable fun t => ψ t * g t := fun {ψ} c s j => by
    have : Continuous fun t => ψ t * g t := by
      refine continuous_iff_continuousAt.2 fun t => ?_
      by_cases ht : t ∈ J
      · exact c.continuousAt.mul (cg.continuousAt (oJ.mem_nhds ht))
      · have : ψ =ᶠ[𝓝 t] 0 := notMem_tsupport_iff_eventuallyEq.1 fun k => ht (j k)
        exact (continuousAt_const (y := (0 : ℝ))).congr (this.mono fun y hy => by simp [hy])
    exact this.integrable_of_hasCompactSupport s.mul_right
  set c0 := ∫ t, φ t * g t with hc0
  have key : ∀ t ∈ J, g t - c0 = 0 := still0 oJ (cg.sub continuousOn_const) fun ψ cψ kψ sψ => by
    set q := ∫ t, ψ t with hq
    set η : ℝ → ℝ := fun t => ψ t - q * φ t with hη
    have cη : ContDiff ℝ ∞ η := cψ.sub (contDiff_const.mul cφ)
    -- a closed stretch that holds both
    have ck : IsCompact (tsupport ψ ∪ tsupport φ) := kψ.isCompact.union kφ.isCompact
    have ne : (tsupport ψ ∪ tsupport φ).Nonempty := by
      by_contra k; rw [not_nonempty_iff_eq_empty, union_empty_iff] at k
      rw [tsupport_eq_empty_iff.1 k.2] at iφ; simp at iφ
    obtain ⟨a, ha⟩ := ck.exists_isLeast ne; obtain ⟨b, hb⟩ := ck.exists_isGreatest ne
    have ab : Icc a b ⊆ J := oc.out (union_subset sψ sφ ha.1) (union_subset sψ sφ hb.1)
    have η0 : ∀ t ∉ Icc a b, η t = 0 := fun t ht => by
      have k : t ∉ tsupport ψ ∪ tsupport φ := fun k => ht ⟨ha.2 k, hb.2 k⟩
      simp only [hη]; rw [image_eq_zero_of_notMem_tsupport fun q => k (.inl q), image_eq_zero_of_notMem_tsupport fun q => k (.inr q)]; ring
    have η1 : ∫ t, η t = 0 := by
      simp only [hη]; rw [integral_sub (cψ.continuous.integrable_of_hasCompactSupport kψ) ((cφ.continuous.integrable_of_hasCompactSupport kφ).const_mul q), integral_const_mul, iφ]; ring
    set T : ℝ → ℝ := fun t => ∫ s in a..t, η s with hT
    have dT : ∀ t, HasDerivAt T (η t) t := fun t => (cη.continuous.integral_hasStrictDerivAt a t).hasDerivAt
    have eT : deriv T = η := funext fun t => (dT t).deriv
    have cT : ContDiff ℝ ∞ T := contDiff_infty_iff_deriv.2 ⟨fun t => (dT t).differentiableAt, by rw [eT]; exact cη⟩
    have T0 : ∀ t ∉ Icc a b, T t = 0 := fun t ht => by
      rcases not_and_or.1 ht with l | l
      · rw [hT]; simp only; rw [intervalIntegral.integral_symm, intervalIntegral.integral_of_le (not_le.1 l).le, neg_eq_zero]
        refine (setIntegral_congr_ae measurableSet_Ioc ((ae_iff.2 (by simp : volume {s : ℝ | ¬ s ≠ a} = 0)).mono fun s hs hI => η0 s fun k => hs (le_antisymm hI.2 k.1))).trans (by simp)
      · have l' := (not_le.1 l).le
        have ab' : a ≤ b := ha.2 hb.1
        rw [hT]; simp only; rw [intervalIntegral.integral_of_le (ab'.trans l'), ← η1, ← integral_indicator measurableSet_Ioc]
        refine integral_congr_ae ((ae_iff.2 (by simp : volume {s : ℝ | ¬ s ≠ a} = 0)).mono fun s hs => ?_)
        by_cases hs' : s ∈ Ioc a t
        · exact indicator_of_mem hs' _
        · rw [indicator_of_notMem hs', η0 s fun k => hs' ⟨lt_of_le_of_ne k.1 (Ne.symm hs), k.2.trans l'⟩]
    have kT : HasCompactSupport T := HasCompactSupport.intro isCompact_Icc T0
    have sT : tsupport T ⊆ J := (closure_minimal (fun t ht => by by_contra k; exact ht (T0 t k)) isClosed_Icc).trans ab
    have z := h T cT kT sT
    rw [eT] at z
    have i1 := gi cψ.continuous kψ sψ; have i2 := gi cφ.continuous kφ sφ
    have e1 : ∫ t, η t * g t = (∫ t, ψ t * g t) - q * c0 := by
      rw [hc0, ← integral_const_mul, ← integral_sub i1 (i2.const_mul q)]; exact integral_congr_ae (.of_forall fun t => by simp only [hη]; ring)
    have e2 : ∫ t, ψ t * (g t - c0) = (∫ t, ψ t * g t) - q * c0 := by
      rw [hq, ← integral_mul_const, ← integral_sub i1 ((cψ.continuous.integrable_of_hasCompactSupport kψ).mul_const c0)]; exact integral_congr_ae (.of_forall fun t => by ring)
    rw [e2, ← e1, z]
  intro t' h'
  linarith [key t0 h0, key t' h']

/-! ### a function whose slopes sum to nothing against everything is a number -/
lemma steady {g : Space → ℝ} (cg : Continuous g) (h : ∀ φ : Space → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∀ v, ∫ x, g x * fderiv ℝ φ x v = 0) (x y : Space) : g x = g y := by
  let φ : ℕ → ContDiffBump (0 : Space) := fun n => ⟨1 / ((n : ℝ) + 2), 1 / ((n : ℝ) + 1), by positivity, one_div_lt_one_div_of_lt (by positivity) (by linarith)⟩
  have lim : Tendsto (fun n => (φ n).rOut) atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  have k := fun x => ContDiffBump.convolution_tendsto_right_of_continuous (μ := (volume : Measure Space)) lim cg x
  have c : ∀ n x y, (MeasureTheory.convolution ((φ n).normed volume) g (ContinuousLinearMap.lsmul ℝ ℝ) volume) x = (MeasureTheory.convolution ((φ n).normed volume) g (ContinuousLinearMap.lsmul ℝ ℝ) volume) y := fun n => by
    have cp : ContDiff ℝ ∞ ((φ n).normed (volume : Measure Space)) := (φ n).contDiff_normed
    have sp : HasCompactSupport ((φ n).normed (volume : Measure Space)) := (φ n).hasCompactSupport_normed
    have d := fun x => sp.hasFDerivAt_convolution_left (ContinuousLinearMap.lsmul ℝ ℝ) (cp.of_le (m := 1) (by simp)) cg.locallyIntegrable x (μ := volume)
    refine is_const_of_fderiv_eq_zero (𝕜 := ℝ) (fun x => (d x).differentiableAt) fun x => ?_
    rw [(d x).fderiv]; ext v
    have ci : ConvolutionExistsAt (fderiv ℝ ((φ n).normed (volume : Measure Space))) g x ((ContinuousLinearMap.lsmul ℝ ℝ).precompL Space) volume :=
      (sp.fderiv ℝ).convolutionExists_left _ (cp.continuous_fderiv (by simp)) cg.locallyIntegrable x
    rw [convolution_def, ContinuousLinearMap.integral_apply ci]
    -- turned over
    set ψ : Space → ℝ := fun y => (φ n).normed volume (x - y) with hψ
    have cψ : ContDiff ℝ ∞ ψ := cp.comp (contDiff_const.sub contDiff_id)
    have sψ : HasCompactSupport ψ := sp.comp_homeomorph (Homeomorph.subLeft x)
    have z := h ψ cψ sψ (-v)
    rw [← integral_sub_left_eq_self _ _ x] at z
    rw [zero_apply, ← z]
    refine integral_congr_ae (.of_forall fun y => ?_)
    have dψ : fderiv ℝ ψ (x - y) (-v) = fderiv ℝ ((φ n).normed (volume : Measure Space)) y v := by
      have a : HasFDerivAt ψ ((fderiv ℝ ((φ n).normed (volume : Measure Space)) (x - (x - y))).comp (-(ContinuousLinearMap.id ℝ Space))) (x - y) :=
        ((cp.differentiable (by simp)) _).hasFDerivAt.comp (x - y) ((hasFDerivAt_id _).const_sub x)
      rw [a.fderiv]; simp
    simp only [dψ]; simp [ContinuousLinearMap.precompL_apply, mul_comm]
  exact tendsto_nhds_unique (k x) ((k y).congr fun n => c n y x)
end LCC14
