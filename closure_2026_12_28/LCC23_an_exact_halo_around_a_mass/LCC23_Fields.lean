import LCC22_Fields
import LCC23_Act
/-! A round world with the relations `Eqs`: the action does not change to first order, whichever of its fields (or the helper) is changed. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC22
open LCC1 LCC3 LCC21
open LCC2 hiding far
open LCC13 hiding far
open LCC19.Whole (Big TT Chg Den big there see see1 slo slo_cont slo_zero see_zero chF chL tab_bump)

lemma three {μ : Measure Event} {p q r : Event → ℝ} (hp : Integrable p μ) (hq : Integrable q μ) (hr : Integrable r μ) : ∫ e, (p e - q e - r e) ∂μ = ∫ e, p e ∂μ - ∫ e, q e ∂μ - ∫ e, r e ∂μ := by
  rw [integral_sub (f := fun e => p e - q e) (hp.sub hq) hr, integral_sub hp hq]
lemma out_one {e : Event} (h : 0 < far e) : ‖out e‖ = 1 := by
  unfold out; rw [norm_smul, norm_inv, Real.norm_of_nonneg h.le]; exact inv_mul_cancel₀ h.ne'
/-- a weight that grows like 1/r at the centre can be summed -/
lemma weight {G : ℝ → ℝ} (mG : Measurable G) {A C : ℝ} (hC : ∀ r, 0 < r → r ≤ A → r * |G r| ≤ C) {K : Set Event} (cK : IsCompact K) (hA : ∀ e ∈ K, |e 0| ≤ A ∧ far e ≤ A) : IntegrableOn (fun e => G (far e)) {e | e ∈ K ∧ 0 < far e} := by
  have mS : MeasurableSet {e : Event | e ∈ K ∧ 0 < far e} := cK.measurableSet.inter (measurableSet_lt measurable_const far_c.measurable)
  have a : IntegrableOn (fun e : Event => (far e)⁻¹) {e | e ∈ K ∧ 0 < far e} := (inv_far A).mono_set fun e he => hA e he.1
  refine (a.const_mul C).mono' (mG.comp far_c.measurable).aestronglyMeasurable ((ae_restrict_iff' mS).2 (ae_of_all _ fun e he => ?_))
  rw [Real.norm_eq_abs, ← div_eq_mul_inv, le_div_iff₀ he.2, mul_comm]; exact hC _ he.2 (hA e he.1).2
variable {w : Law} {b : Body} {tau : ℝ} {T : Set ℝ} {x u z F dx du dF : ℝ → ℝ}
section
variable (E : Eqs w b tau T x u z F dx du dF)
include E
theorem round_all {J : Set ℝ} {f : Event → Chg} (hf : LCC3.Bump J f) (fs : ∀ e i j, (f e).1 i j = (f e).1 j i) :
    HasDerivAt (fun s : ℝ => LCC12.change w b.stuff b.story.F b.story.l (chF b.story.F f s) (chL b.story.l f s)) 0 0 := by
  have cK : IsCompact (tsupport f) := hf.2.1.isCompact
  obtain ⟨A, A0, hA⟩ := compact_room cK
  set S : Set Event := {e | e ∈ tsupport f ∧ 0 < far e} with hS
  have mS : MeasurableSet S := cK.measurableSet.inter (measurableSet_lt measurable_const far_c.measurable)
  have fin : volume S < ⊤ := (measure_mono fun e he => he.1).trans_lt cK.measure_lt_top
  have cd : Continuous fun e => see (f e, slo f e) := see.continuous.comp (hf.1.continuous.prodMk (slo_cont hf.1))
  have cd1 : Continuous fun e => see1 (f e) := see1.continuous.comp hf.1.continuous
  have ball : ∀ e ∈ S, (far e, out e) ∈ Icc (0 : ℝ) A ×ˢ Metric.closedBall (0 : Space) 1 := fun e he => ⟨⟨he.2.le, (hA e he.1).2⟩, by rw [mem_closedBall_zero_iff]; exact (out_one he.2).le⟩
  have kq : ContinuousOn (big b.story.F b.story.l) S := ContinuousOn.congr (f := fun e => bB b x u z (far e) (out e))
    (fun e he => (ContinuousAt.comp (g := fun p : ℝ × Space => bB b x u z p.1 p.2) (f := fun e => (far e, out e)) (bB_c E).continuousAt (far_c.continuousAt.prodMk (out_ca he.2))).continuousWithinAt) fun e he => story_big E he.2
  have kt : Continuous (there b.story.F) := by
    rw [show there b.story.F = _ from funext (story_there b)]; exact (there_c E).comp far_c
  obtain ⟨C, hC⟩ := E.tame A
  have v0 := vary_one (Φ := Den w) ((isCompact_Icc.prod (isCompact_closedBall (0 : Space) 1)).image (bB_c E)) (cK.image cd) (by rintro _ ⟨p, -, rfl⟩; exact bB_cd E p.1 p.2) mS (q := big b.story.F b.story.l) (d := fun e => see (f e, slo f e))
    (fun e he => ⟨(far e, out e), ball e he, (story_big E he.2).symm⟩) (fun e he => ⟨e, he.1, rfl⟩) kq cd.continuousOn (c := fun _ => 1) (integrableOn_const fin.ne)
  have v1 := vary_one (Φ := La 1 0) (isCompact_Icc.image (there_c E)) (cK.image cd1) (by rintro _ ⟨r, -, rfl⟩; exact La_cd (pos2 E r).1 (pos2 E r).2 1 0) mS (q := there b.story.F) (d := fun e => see1 (f e))
    (fun e he => ⟨far e, (ball e he).1, (story_there b e).symm⟩) (fun e he => ⟨e, he.1, rfl⟩) kt.continuousOn cd1.continuousOn (c := fun e => b.M (far e)) (weight E.meas.1 (fun r h hr => (hC r h hr).1) cK hA)
  have v2 := vary_one (Φ := La 0 1) (isCompact_Icc.image (there_c E)) (cK.image cd1) (by rintro _ ⟨r, -, rfl⟩; exact La_cd (pos2 E r).1 (pos2 E r).2 0 1) mS (q := there b.story.F) (d := fun e => see1 (f e))
    (fun e he => ⟨far e, (ball e he).1, (story_there b e).symm⟩) (fun e he => ⟨e, he.1, rfl⟩) kt.continuousOn cd1.continuousOn (c := fun e => b.m (far e)) (weight E.meas.2 (fun r h hr => (hC r h hr).2) cK hA)
  have key := (v0.2.2.fun_sub v1.2.2).fun_sub v2.2.2
  have val : ∫ e in S, Iv w b f e = 0 := by
    have o : ∀ᵐ e : Event, e ∉ S → Iv w b f e = 0 := by
      filter_upwards [far_pos_ae] with e h he
      have q := near0 (fun q => he ⟨q, h⟩ : e ∉ tsupport f)
      unfold Iv; rw [slo_zero q, q.self_of_nhds, see_zero, map_zero, map_zero, map_zero, map_zero]; ring
    rw [setIntegral_eq_integral_of_ae_compl_eq_zero o, ← (Pc_null E hf).2]
    refine integral_congr_ae ?_
    filter_upwards [far_pos_ae, thin E.T0] with e h ht using Iv_val E (hf.1.differentiable (by simp)) fs h ht
  refine (key.congr_deriv ((three v0.2.1 v1.2.1 v2.2.1).symm.trans val)).congr_of_eventuallyEq ?_
  filter_upwards [dens_ch E hf, v0.1, v1.1, v2.1] with s hs i0 i1 i2
  have o : ∀ᵐ e : Event, e ∉ S → LCC11.dens w b.stuff (chF b.story.F f s) (chL b.story.l f s) e - LCC11.dens w b.stuff b.story.F b.story.l e = 0 := by
    filter_upwards [far_pos_ae] with e h he
    have q : e ∉ tsupport f := fun q => he ⟨q, h⟩
    rw [LCC19.Whole.far w b.stuff (near0 q) (fun j => by show f (spot (fun _ => (0 : Space)) e) = 0; rw [still_spot]; exact image_eq_zero_of_notMem_tsupport q) s, sub_self]
  show ∫ e, (LCC11.dens w b.stuff (chF b.story.F f s) (chL b.story.l f s) e - LCC11.dens w b.stuff b.story.F b.story.l e) = _
  rw [← setIntegral_eq_integral_of_ae_compl_eq_zero o]
  exact (setIntegral_congr_fun mS fun e he => hs e he.2).trans (three i0 i1 i2)
lemma kind_none {J : Set ℝ} {f : Event → Chg} (hf : LCC3.Bump J f) (fs : ∀ e i j, (f e).1 i j = (f e).1 j i) {W : ℝ → World 1} {L : ℝ → Event → Space} (hF : ∀ t, W t = chF b.story.F f t) (hL : ∀ t, L t = chL b.story.l f t) :
    HasDerivAt (fun t : ℝ => LCC12.change w b.stuff b.story.F b.story.l (W t) (L t)) 0 0 := by simp only [hF, hL]; exact round_all E hf fs
/-- Steady, once the places of the matter are done -/
theorem steady_of {J : Set ℝ} (pl : ∀ V : Event → Space, LCC3.Bump J V → HasDerivAt (fun s : ℝ => LCC12.change w b.stuff b.story.F b.story.l { b.story.F with v := Function.update b.story.F.v 0 fun e => b.story.F.v 0 e + s • V e } b.story.l) 0 0) :
    LCC12.Steady w b.stuff J b.story.F b.story.l where
  metric H hs hb := by
    refine kind_none E (f := fun e => (((fun i j => H e i j) : TT), 0, 0, 0)) (bump_map (p := fun x : TT => ((x, 0, 0, 0) : Chg)) (by fun_prop) rfl (tab_bump hb)) (fun e i j => ?_) (fun t => by one_field) fun t => by funext e; simp [chL]
    have := congrFun (congrFun (hs e) i) j; exact this.symm
  y f hf := kind_none E (f := fun e => (0, (f e, 0, 0, 0), 0, 0)) (bump_map (p := fun x : ℝ => ((0, (x, 0, 0, 0), 0, 0) : Chg)) (by fun_prop) rfl hf) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  nu f hf := kind_none E (f := fun e => (0, (0, f e, 0, 0), 0, 0)) (bump_map (p := fun x : ℝ => ((0, (0, x, 0, 0), 0, 0) : Chg)) (by fun_prop) rfl hf) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  kap f hf := kind_none E (f := fun e => (0, (0, 0, f e, 0), 0, 0)) (bump_map (p := fun x : ℝ => ((0, (0, 0, x, 0), 0, 0) : Chg)) (by fun_prop) rfl hf) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  mu f hf := kind_none E (f := fun e => (0, (0, 0, 0, f e), 0, 0)) (bump_map (p := fun x : ℝ => ((0, (0, 0, 0, x), 0, 0) : Chg)) (by fun_prop) rfl hf) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  P V hV := kind_none E (f := fun e => (0, 0, (V e, 0, 0, 0), 0)) (bump_map (p := fun x : Space => ((0, 0, (x, 0, 0, 0), 0) : Chg)) (by fun_prop) rfl hV) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  Q V hV := kind_none E (f := fun e => (0, 0, (0, V e, 0, 0), 0)) (bump_map (p := fun x : Space => ((0, 0, (0, x, 0, 0), 0) : Chg)) (by fun_prop) rfl hV) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  Z V hV := kind_none E (f := fun e => (0, 0, (0, 0, V e, 0), 0)) (bump_map (p := fun x : Space => ((0, 0, (0, 0, x, 0), 0) : Chg)) (by fun_prop) rfl hV) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  Xi V hV := kind_none E (f := fun e => (0, 0, (0, 0, 0, V e), 0)) (bump_map (p := fun x : Space => ((0, 0, (0, 0, 0, x), 0) : Chg)) (by fun_prop) rfl hV) (fun _ _ _ => rfl) (fun t => by one_field) fun t => by funext e; simp [chL]
  v j V hV := by
    have : j = 0 := Subsingleton.elim _ _
    subst this; exact pl V hV
  helper V hV := kind_none E (f := fun e => (0, 0, 0, V e)) (bump_map (p := fun x : Space => ((0, 0, 0, x) : Chg)) (by fun_prop) rfl hV) (fun _ _ _ => rfl) (fun t => by one_field) fun t => rfl
end
end LCC23
