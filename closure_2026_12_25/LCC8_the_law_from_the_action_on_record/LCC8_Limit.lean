import LCC8_Clock
import LCC1_Body
/-! V4 to V6: the slow limit of the action on record, the law from it, and bodies at rest in it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC8
open LCC1 LCC2

/-! ### the new terms near flat space-time -/
lemma dinv_smul (g : Tab) (s : ℝ) (k : Slopes) (c a b : Fin 4) : dinv g (s • k) c a b = s * dinv g k c a b := by
  simp only [dinv, Pi.smul_apply, Matrix.smul_apply, smul_eq_mul, Finset.mul_sum, mul_neg]
  congr 1; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring

lemma lean_smul (g : Tab) (s : ℝ) (k : Slopes) : lean g (s • k) = s • lean g k := by
  ext j; change lapse g ^ 2 / 2 * dinv g (s • k) j.succ 0 0 = s * (lapse g ^ 2 / 2 * dinv g k j.succ 0 0); rw [dinv_smul]; ring

lemma inner_lean (P : Space) (g : Tab) (k : Slopes) : ⟪P, lean g k⟫ = ∑ j : Fin 3, P j * (lapse g ^ 2 / 2 * dinv g k j.succ 0 0) := by
  rw [inner3, Fin.sum_univ_three]; rfl

section cont
variable {T : Type*} [TopologicalSpace T] {g : T → Tab} {k : T → Slopes} {t : T}

lemma ca_term {P : T → Space} (hP : ContinuousAt P t) (hg : ContinuousAt g t) (hd : (g t).det ≠ 0) (hn : (g t)⁻¹ 0 0 < 0) (hk : ∀ c a b, ContinuousAt (fun z => k z c a b) t) :
    ContinuousAt (fun z => ⟪P z, lean (g z) (k z)⟫) t := by
  have I := ca_inv hg hd
  have p : ∀ i : Fin 3, ContinuousAt (fun z => P z i) t := fun i => (EuclideanSpace.proj i : Space →L[ℝ] ℝ).continuous.continuousAt.comp hP
  have J : ∀ c a b, ContinuousAt (fun z => dinv (g z) (k z) c a b) t := fun c a b => by
    unfold dinv
    exact (tendsto_finsetSum _ fun d _ => tendsto_finsetSum _ fun e _ => ((I a d).mul (hk c d e)).mul (I e b)).neg
  simp only [inner_lean]
  exact tendsto_finsetSum _ fun j _ => (p j).mul ((((ca_lapse hg hd hn).pow 2).div_const 2).mul (J _ _ _))
end cont

/-- what the action on record has beyond RFM3's, over s^2, at one place -/
noncomputable def extra (kap mu s : ℝ) (m : Tab) (k : Slopes) (P : Space) (y : ℝ) : ℝ :=
  vol (eta + s • m) * (s * y * ⟪P, lean (eta + s • m) k⟫ + kap / lapse (eta + s • m) * mu)

lemma near_extra (B : ℝ) {e : ℝ} (he : 0 < e) (kap mu : ℝ) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ q ∈ (Box B ×ˢ Box3 B) ×ˢ (Metric.closedBall (0 : Space) B ×ˢ Icc (-B) B),
    |extra kap mu s q.1.1 q.1.2 q.2.1 q.2.2 - kap * mu| ≤ e := by
  have := unif (((box_compact B).prod (box3_compact B)).prod ((isCompact_closedBall (0 : Space) B).prod (isCompact_Icc (a := -B) (b := B))))
    (E := fun z : ℝ × ((Tab × Slopes) × (Space × ℝ)) => extra kap mu z.1 z.2.1.1 z.2.1.2 z.2.2.1 z.2.2.2) (fun q _ => ?_) he
  · simpa only [extra, bend_zero, eta_vol, eta_lapse, one_mul, zero_mul, zero_add, div_one] using this
  · have hg : ContinuousAt (fun z : ℝ × ((Tab × Slopes) × (Space × ℝ)) => eta + z.1 • z.2.1.1) (0, q) :=
      (continuous_const.add (continuous_fst.smul (continuous_fst.comp (continuous_fst.comp continuous_snd)))).continuousAt
    have n0 : (eta + (0 : ℝ) • q.1.1).det ≠ 0 := by simpa only [bend_zero] using eta_ne
    have n1 : (eta + (0 : ℝ) • q.1.1)⁻¹ 0 0 < 0 := by simpa only [bend_zero] using eta_neg
    have hP : Continuous fun z : ℝ × ((Tab × Slopes) × (Space × ℝ)) => z.2.2.1 := by fun_prop
    have hy : Continuous fun z : ℝ × ((Tab × Slopes) × (Space × ℝ)) => z.1 * z.2.2.2 := by fun_prop
    have hk : ∀ c a b, ContinuousAt (fun z : ℝ × ((Tab × Slopes) × (Space × ℝ)) => z.2.1.2 c a b) (0, q) := fun c a b =>
      ((continuous_apply c).comp (continuous_snd.comp (continuous_fst.comp continuous_snd)) |>.matrix_elem a b).continuousAt
    unfold extra
    exact (ca_vol hg).mul ((hy.continuousAt.mul (ca_term hP.continuousAt hg n0 n1 hk)).add ((continuousAt_const.div (ca_lapse hg n0 n1) (lapse_pos n1).ne').mul continuousAt_const))

variable (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ)

lemma actAt_eq {s : ℝ} (hs : 0 < s) (F : Fields) (x : Space) : actAt c n mu rb rc u s hs F x =
    relAt c n rb rc u s hs F x + s ^ 2 * extra n.kap mu s (F.h x) (still F.h x) (F.P x) (F.y x) + s ^ 2 * (rc x * n.kap * (lapse (eta + s • F.h (F.X x)) - 1)) := by
  simp only [actAt, act, relAt, rel, extra, Fields.far, LCC2.Num.far, still_far, lean_smul, real_inner_smul_left, real_inner_smul_right]
  ring

lemma act_near {B e : ℝ} (hB : 0 ≤ B) (he : 0 < e) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ (hs : 0 < s) (F : Fields) (x : Space), Good B F x →
    |actAt c n mu rb rc u s hs F x - (cst c n rb rc u s x + s ^ 2 * (n.kap * mu)) - s ^ 2 * slow c n rb rc F x| ≤ s ^ 2 * (e * ((c0 c n B + 1 + |n.kap|) * bd rb rc u x)) := by
  filter_upwards [rel_near c n rb rc u hB he, near_extra B he n.kap mu, near_lapse B he] with s a1 a2 a3 hs F x g
  have b1 := a1 hs F x g
  have b2 := a2 ((F.h x, still F.h x), (F.P x, F.y x)) ⟨⟨g.h, g.k⟩, ⟨g.P, g.y⟩⟩
  have b3 := a3 _ g.hX
  have s2 : 0 < s ^ 2 := by positivity
  rw [actAt_eq]
  set r := relAt c n rb rc u s hs F x
  set E := extra n.kap mu s (F.h x) (still F.h x) (F.P x) (F.y x)
  set l := lapse (eta + s • F.h (F.X x))
  have id1 : r + s ^ 2 * E + s ^ 2 * (rc x * n.kap * (l - 1)) - (cst c n rb rc u s x + s ^ 2 * (n.kap * mu)) - s ^ 2 * slow c n rb rc F x =
      (r - cst c n rb rc u s x - s ^ 2 * slow c n rb rc F x) + s ^ 2 * (E - n.kap * mu) + s ^ 2 * (rc x * n.kap * (l - 1)) := by ring
  have t2 : |s ^ 2 * (E - n.kap * mu)| ≤ s ^ 2 * e := by rw [abs_mul, abs_of_pos s2]; exact mul_le_mul_of_nonneg_left b2 s2.le
  have t3 : |s ^ 2 * (rc x * n.kap * (l - 1))| ≤ s ^ 2 * (|rc x| * |n.kap| * e) := by
    rw [abs_mul, abs_of_pos s2, abs_mul, abs_mul]; exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left b3 (by positivity)) s2.le
  rw [id1]
  refine (abs_add_le _ _).trans ((add_le_add ((abs_add_le _ _).trans (add_le_add b1 t2)) t3).trans ?_)
  have w : 1 + |rc x| * |n.kap| ≤ (1 + |n.kap|) * bd rb rc u x := by
    unfold bd
    have h1 := abs_nonneg (rb x); have h2 := abs_nonneg (rc x); have h3 := abs_nonneg (rc x * u x); have h4 := abs_nonneg n.kap
    nlinarith [mul_nonneg h4 h1, mul_nonneg h4 h3]
  have : s ^ 2 * (e * ((c0 c n B + 1 + |n.kap|) * bd rb rc u x)) - (s ^ 2 * (e * (c0 c n B * bd rb rc u x)) + s ^ 2 * e + s ^ 2 * (|rc x| * |n.kap| * e)) =
      s ^ 2 * e * ((1 + |n.kap|) * bd rb rc u x - (1 + |rc x| * |n.kap|)) := by ring
  have : 0 ≤ s ^ 2 * e * ((1 + |n.kap|) * bd rb rc u x - (1 + |rc x| * |n.kap|)) := mul_nonneg (by positivity) (by linarith)
  linarith

lemma actAt_meas {F : Fields} (hF : Fair F) (hb : LocallyIntegrable rb) (hc : LocallyIntegrable rc) (hu : LocallyIntegrable fun x => rc x * u x) {s : ℝ} (hs : 0 < s) :
    AEStronglyMeasurable (actAt c n mu rb rc u s hs F) volume := by
  have h : ∀ a b, Measurable fun x => (eta + s • F.h x) a b := fun a b => measurable_const.add ((hF.h_cont a b).measurable.const_mul s)
  have hX : ∀ a b, Measurable fun x => (eta + s • F.h (F.X x)) a b := fun a b => measurable_const.add (((hF.h_cont a b).comp hF.X).measurable.const_mul s)
  have I := me_inv h
  have p : ∀ i : Fin 3, Measurable fun x => F.P x i := fun i => (EuclideanSpace.proj i : Space →L[ℝ] ℝ).continuous.measurable.comp hF.P_meas
  have J : ∀ c a b, Measurable fun x => dinv (eta + s • F.h x) (still F.h x) c a b := fun c a b => by
    unfold dinv
    exact (Finset.measurable_sum _ fun d _ => Finset.measurable_sum _ fun e _ => ((I a d).mul (still_meas F.h c d e)).mul (I e b)).neg
  have L : Measurable fun x => ⟪F.P x, lean (eta + s • F.h x) (still F.h x)⟫ := by
    simp only [inner_lean]
    exact Finset.measurable_sum _ fun j _ => (p j).mul ((((me_lapse h).pow_const 2).div_const 2).mul (J _ _ _))
  have m1 : Measurable fun x => s ^ 2 * extra n.kap mu s (F.h x) (still F.h x) (F.P x) (F.y x) :=
    ((me_vol h).mul (((hF.y_cont.measurable.const_mul s).mul L).add ((measurable_const.div (me_lapse h)).mul_const mu))).const_mul _
  have m2 : Measurable fun x => s ^ 2 * (n.kap * (lapse (eta + s • F.h (F.X x)) - 1)) := (((me_lapse hX).sub_const 1).const_mul _).const_mul _
  refine (((relAt_meas c n rb rc u hF hb hc hu hs).add m1.aestronglyMeasurable).add (hc.aestronglyMeasurable.mul m2.aestronglyMeasurable)).congr (ae_of_all _ fun x => ?_)
  simp only [Pi.add_apply, Pi.mul_apply]; rw [actAt_eq]; ring

theorem v4 : V4 := by
  intro c n mu rb rc u hb hc hu F F' hF hF' R hR err herr
  obtain ⟨B, g, g', hB⟩ := ((good_eventually hF R).and ((good_eventually hF' R).and (eventually_ge_atTop (0 : ℝ)))).exists
  obtain ⟨C1, C1p, hC1⟩ := slow_bound c n rb rc u hB
  set K := Metric.closedBall (0 : Space) R with hKdef
  have hK : IsCompact K := isCompact_closedBall _ _
  have mK : MeasurableSet K := hK.isClosed.measurableSet
  have la : ∀ {r : Space → ℝ}, LocallyIntegrable r → LocallyIntegrable fun x => |r x| := fun h => by simpa using loc_abs h 1
  have ibd : IntegrableOn (bd rb rc u) K := by
    have h1 : IntegrableOn (fun _ : Space => (1 : ℝ)) K := integrableOn_const hK.measure_lt_top.ne
    exact ((h1.add ((la hb).integrableOn_isCompact hK)).add ((la hc).integrableOn_isCompact hK)).add ((la hu).integrableOn_isCompact hK)
  have bd0 : ∀ x, 0 ≤ bd rb rc u x := fun x => by unfold bd; positivity
  have J0 : 0 ≤ ∫ x in K, bd rb rc u x := integral_nonneg bd0
  set C0 := c0 c n B + 1 + |n.kap| with hC0
  have C0p : 0 ≤ C0 := by have := c.hG; rw [hC0]; unfold c0; positivity
  set J := ∫ x in K, bd rb rc u x
  let e := err / (2 * C0 * J + 1)
  have he : 0 < e := by positivity
  obtain ⟨del, d0, hdel⟩ := Metric.eventually_nhds_iff.1 (act_near c n mu rb rc u hB he)
  refine ⟨del, d0, fun s hs hsd => ?_⟩
  have near := hdel (y := s) (by rw [Real.dist_eq, sub_zero, abs_of_pos hs]; exact hsd) hs
  let d : Space → ℝ := fun x => actAt c n mu rb rc u s hs F' x - actAt c n mu rb rc u s hs F x
  let q : Space → ℝ := fun x => slow c n rb rc F' x - slow c n rb rc F x
  have s2 : 0 < s ^ 2 := by positivity
  have out : ∀ x, x ∉ K → d x = 0 ∧ q x = 0 := fun x hx => by
    have hx' : R < ‖x‖ := by simpa [hKdef] using hx
    obtain ⟨o1, o2, o3, o4, o5⟩ := hR x hx'
    have op : ∀ᶠ z in 𝓝 x, R < ‖z‖ := (isOpen_lt continuous_const continuous_norm).mem_nhds hx'
    have k : still F'.h x = still F.h x := by
      funext c a b
      refine Fin.cases rfl (fun i => ?_) c
      have : (fun z => F'.h z a b) =ᶠ[𝓝 x] fun z => F.h z a b := op.mono fun z hz => by simp only [(hR z hz).1]
      rw [still_succ, still_succ, this.fderiv_eq]
    have gy : gradient F'.y x = gradient F.y x := by
      have : F'.y =ᶠ[𝓝 x] F.y := op.mono fun z hz => (hR z hz).2.1
      unfold gradient; rw [this.fderiv_eq]
    constructor
    · simp only [d, actAt_eq, relAt_eq, o1, o2, o3, o4, o5, k, gy, sub_self]
    · simp only [q, slow, o1, o2, o3, o4, o5, k, gy, sub_self]
  have q1 : ∀ x ∈ K, |q x| ≤ 2 * C1 * bd rb rc u x := fun x hx => by
    refine (abs_sub _ _).trans ?_
    linarith [hC1 F' x (g' x hx), hC1 F x (g x hx)]
  have d1 : ∀ x ∈ K, |d x / s ^ 2 - q x| ≤ 2 * e * C0 * bd rb rc u x := fun x hx => by
    have h1 := near F' x (g' x hx)
    have h2 := near F x (g x hx)
    set z := cst c n rb rc u s x + s ^ 2 * (n.kap * mu)
    have : d x / s ^ 2 - q x = ((actAt c n mu rb rc u s hs F' x - z - s ^ 2 * slow c n rb rc F' x) - (actAt c n mu rb rc u s hs F x - z - s ^ 2 * slow c n rb rc F x)) / s ^ 2 := by
      simp only [d, q]; field_simp; ring
    rw [this, abs_div, abs_of_pos s2, div_le_iff₀ s2]
    refine (abs_sub _ _).trans ((add_le_add h1 h2).trans (le_of_eq (by ring)))
  have mq : AEStronglyMeasurable q volume := (slow_meas c n rb rc hF' hb hc).sub (slow_meas c n rb rc hF hb hc)
  have md : AEStronglyMeasurable d volume := (actAt_meas c n mu rb rc u hF' hb hc hu hs).sub (actAt_meas c n mu rb rc u hF hb hc hu hs)
  have dom : ∀ {f : Space → ℝ} {A : ℝ}, AEStronglyMeasurable f volume → (∀ x ∈ K, |f x| ≤ A * bd rb rc u x) → (∀ x, x ∉ K → f x = 0) →
      Integrable f ∧ |∫ x, f x| ≤ A * J := fun {f A} mf h1 h2 => by
    have i1 : Integrable (K.indicator fun x => A * bd rb rc u x) := (integrable_indicator_iff mK).2 (ibd.const_mul A)
    have b1 : ∀ x, |f x| ≤ K.indicator (fun x => A * bd rb rc u x) x := fun x => by
      by_cases hx : x ∈ K
      · rw [indicator_of_mem hx]; exact h1 x hx
      · rw [indicator_of_notMem hx, h2 x hx, abs_zero]
    have i2 : Integrable f := i1.mono' mf (ae_of_all _ b1)
    refine ⟨i2, abs_integral_le_integral_abs.trans ((integral_mono i2.abs i1 b1).trans (le_of_eq ?_))⟩
    rw [integral_indicator mK, integral_const_mul]
  have iq := (dom mq q1 fun x hx => (out x hx).2).1
  have r := dom (f := fun x => d x / s ^ 2 - q x) (A := 2 * e * C0) ((by simpa only [div_eq_mul_inv] using AEStronglyMeasurable.mul_const md (s ^ 2)⁻¹ : AEStronglyMeasurable (fun x => d x / s ^ 2) volume).sub mq) d1
    fun x hx => by simp only [(out x hx).1, (out x hx).2]; simp
  have id : Integrable fun x => d x / s ^ 2 := by
    have := r.1.add iq
    exact this.congr (ae_of_all _ fun x => by simp only [Pi.add_apply]; ring)
  have fin : (∫ x, d x) / s ^ 2 - ∫ x, q x = ∫ x, (d x / s ^ 2 - q x) := by rw [integral_sub id iq, integral_div]
  change |(∫ x, d x) / s ^ 2 - ∫ x, q x| < err
  rw [fin]
  refine r.2.trans_lt ?_
  have : e * (2 * C0 * J + 1) = err := by simp only [e]; field_simp
  nlinarith

/-! ### rest in the slow limit -/
section rest
variable {c n mu rb rc u}

lemma Comes.unique {F F' : Fields} {l l' : ℝ} (h : Comes c n mu rb rc u F F' l) (h' : Comes c n mu rb rc u F F' l') : l = l' := by
  by_contra ne
  have p : 0 < |l - l'| / 2 := by have := abs_pos.2 (sub_ne_zero.2 ne); linarith
  obtain ⟨d, d0, hd⟩ := h _ p
  obtain ⟨d', d0', hd'⟩ := h' _ p
  have m0 : 0 < min d d' / 2 := by have := lt_min d0 d0'; linarith
  have a := hd _ m0 (by linarith [min_le_left d d'])
  have b := hd' _ m0 (by linarith [min_le_right d d'])
  set z := (∫ x, (actAt c n mu rb rc u (min d d' / 2) m0 F' x - actAt c n mu rb rc u (min d d' / 2) m0 F x)) / (min d d' / 2) ^ 2
  have : |l - l'| ≤ |z - l| + |z - l'| := by
    calc |l - l'| = |(z - l') - (z - l)| := by ring_nf
      _ ≤ |z - l'| + |z - l| := abs_sub _ _
      _ = _ := add_comm _ _
  linarith

/-- where the limit exists, not to change to first order is a matter of the slow action -/
lemma settles_iff {F : Fields} {T : ℝ → Fields} (h : ∀ t, Comes c n mu rb rc u F (T t) (slowChange c n rb rc F (T t))) :
    Settles c n mu rb rc u F T ↔ HasDerivAt (fun t => slowChange c n rb rc F (T t)) 0 0 := by
  refine ⟨fun ⟨l, h1, h2⟩ => ?_, fun d => ⟨_, h, d⟩⟩
  have : l = fun t => slowChange c n rb rc F (T t) := funext fun t => (h1 t).unique (h t)
  rwa [this] at h2

lemma test_lip {f : Space → ℝ} (hf : Par.Test f) : ∃ K, LipschitzWith K f := by
  obtain ⟨C, hC⟩ := (hf.1.continuous_fderiv (by simp)).norm.bounded_above_of_compact_support (hf.2.fderiv ℝ).norm
  exact ⟨Real.toNNReal C, lipschitzWith_of_nnnorm_fderiv_le hf.diff fun x => by
    rw [← NNReal.coe_le_coe, coe_nnnorm]; exact ((le_abs_self _).trans (hC x)).trans (Real.le_coe_toNNReal C)⟩

lemma far_zero {F : Type*} [NormedAddCommGroup F] {f : Space → F} (hf : HasCompactSupport f) : ∃ R : ℝ, ∀ x, R < ‖x‖ → f x = 0 := by
  obtain ⟨R, hR⟩ := hf.isCompact.isBounded.subset_closedBall (0 : Space)
  exact ⟨R, fun x hx => image_eq_zero_of_notMem_tsupport fun h => by have := hR h; rw [mem_closedBall_zero_iff] at this; linarith⟩

lemma lip_sum {f g : Space → ℝ} (hf : ∃ K, LipschitzWith K f) (hg : ∃ K, LipschitzWith K g) (t : ℝ) : ∃ K, LipschitzWith K fun x => f x + t * g x := by
  obtain ⟨K, hK⟩ := hf
  obtain ⟨K', hK'⟩ := hg
  exact ⟨_, hK.add ((lipschitzWith_smul t).comp hK')⟩

variable {h : Space → Tab} {y : Space → ℝ} {P : Space → Space}

/-- to be at rest in the limit of the whole action is to be at rest in the slow one -/
theorem rest_iff (hs : ∀ x, (h x).IsSymm) (hl : ∀ a b, ∃ K, LipschitzWith K fun x => h x a b) (hc : Par.Class rb rc (fun x => pot (h x)) y P)
    (hu : LocallyIntegrable fun x => rc x * u x) : AtRest c n mu rb rc u h y P ↔ Still c n rb rc h y P := by
  have F0 : Fair ⟨h, y, P, id⟩ := ⟨hs, hl, hc.y, hc.P_meas, hc.P_bound, continuous_id⟩
  have V := fun F' hF' R hR => v4 c n mu rb rc u hc.rb hc.rc hu ⟨h, y, P, id⟩ F' F0 hF' R hR
  have a1 : ∀ H : Space → Tab, (∀ x, (H x).IsSymm) → (∀ a b, Par.Test fun x => H x a b) → ∀ t : ℝ,
      Comes c n mu rb rc u ⟨h, y, P, id⟩ ⟨fun x => h x + t • H x, y, P, id⟩ (slowChange c n rb rc ⟨h, y, P, id⟩ ⟨fun x => h x + t • H x, y, P, id⟩) := fun H Hs HT t => by
    choose R hR using fun a => fun b => far_zero (HT a b).2
    obtain ⟨R0, hR0⟩ := (Set.finite_range fun p : Fin 4 × Fin 4 => R p.1 p.2).bddAbove
    refine V _ ⟨fun x => (hs x).add ((Hs x).smul t), fun a b => lip_sum (hl a b) (test_lip (HT a b)) t, hc.y, hc.P_meas, hc.P_bound, continuous_id⟩ R0 fun x hx => ⟨?_, rfl, rfl, rfl, rfl⟩
    have : H x = 0 := by ext a b; exact hR a b x ((hR0 ⟨(a, b), rfl⟩).trans_lt hx)
    simp only [this, smul_zero, add_zero]
  have a2 : ∀ f : Space → ℝ, Par.Test f → ∀ t : ℝ, Comes c n mu rb rc u ⟨h, y, P, id⟩ ⟨h, fun x => y x + t * f x, P, id⟩ (slowChange c n rb rc ⟨h, y, P, id⟩ ⟨h, fun x => y x + t * f x, P, id⟩) := fun f hf t => by
    obtain ⟨R, hR⟩ := far_zero hf.2
    refine V _ ⟨hs, hl, lip_sum hc.y (test_lip hf) t, hc.P_meas, hc.P_bound, continuous_id⟩ R fun x hx => ⟨rfl, ?_, rfl, rfl, rfl⟩
    simp only [hR x hx, mul_zero, add_zero]
  have a3 : ∀ Q : Space → Space, Par.Test Q → ∀ t : ℝ, Comes c n mu rb rc u ⟨h, y, P, id⟩ ⟨h, y, fun x => P x + t • Q x, id⟩ (slowChange c n rb rc ⟨h, y, P, id⟩ ⟨h, y, fun x => P x + t • Q x, id⟩) := fun Q hQ t => by
    obtain ⟨R, hR⟩ := far_zero hQ.2
    obtain ⟨B, hB⟩ := hc.P_bound
    obtain ⟨C, hC⟩ := hQ.1.continuous.bounded_above_of_compact_support hQ.2
    refine V _ ⟨hs, hl, hc.y, hc.P_meas.add (hQ.1.continuous.measurable.const_smul t), ⟨B + |t| * C, fun x => ?_⟩, continuous_id⟩ R fun x hx => ⟨rfl, rfl, ?_, rfl, rfl⟩
    · refine (norm_add_le _ _).trans (add_le_add (hB x) ?_)
      rw [norm_smul, Real.norm_eq_abs]; exact mul_le_mul_of_nonneg_left (hC x) (abs_nonneg _)
    · simp only [hR x hx, smul_zero, add_zero]
  have a4 : ∀ v : Space → Space, Par.Test v → ∀ t : ℝ, Comes c n mu rb rc u ⟨h, y, P, id⟩ ⟨h, y, P, fun x => x + t • v x⟩ (slowChange c n rb rc ⟨h, y, P, id⟩ ⟨h, y, P, fun x => x + t • v x⟩) := fun v hv t => by
    obtain ⟨R, hR⟩ := far_zero hv.2
    refine V _ ⟨hs, hl, hc.y, hc.P_meas, hc.P_bound, continuous_id.add (hv.1.continuous.const_smul t)⟩ R fun x hx => ⟨rfl, rfl, rfl, ?_, rfl⟩
    simp only [hR x hx, smul_zero, add_zero]
  exact ⟨fun s => ⟨fun H Hs HT => (settles_iff (a1 H Hs HT)).1 (s.vary_metric H Hs HT), fun f hf => (settles_iff (a2 f hf)).1 (s.vary_potential f hf),
      fun Q hQ => (settles_iff (a3 Q hQ)).1 (s.vary_flux Q hQ), fun v hv => (settles_iff (a4 v hv)).1 (s.vary_place v hv)⟩,
    fun s => ⟨fun H Hs HT => (settles_iff (a1 H Hs HT)).2 (s.vary_metric H Hs HT), fun f hf => (settles_iff (a2 f hf)).2 (s.vary_potential f hf),
      fun Q hQ => (settles_iff (a3 Q hQ)).2 (s.vary_flux Q hQ), fun v hv => (settles_iff (a4 v hv)).2 (s.vary_place v hv)⟩⟩
end rest

theorem v5 : V5 := fun c lam kap _ rb rc _ h y P h1 hs hl hc hu s => u7 c lam kap rb rc h y P h1 hs hl hc ((rest_iff hs hl hc hu).1 s)

theorem v6 : V6 := by
  have a : ∀ (c : Par) (lam kap mu : ℝ) (rb rc u phi y : Space → ℝ) (P : Space → Space), Par.Class rb rc phi y P → LocallyIntegrable (fun x => rc x * u x) → c.Stationary rb rc phi y P →
      AtRest c ⟨lam, 0, 0, kap⟩ mu rb rc u (fun x => (-2 * phi x) • (1 : Tab)) y P := fun c lam kap mu rb rc u phi y P hc hu s => by
    have e : (fun x => pot ((-2 * phi x) • (1 : Tab))) = phi := funext fun x => pot_unit _
    refine (rest_iff (fun x => by unfold Matrix.IsSymm; simp) (fun a b => ?_) (by rw [e]; exact hc) hu).2 ((u6 c lam kap rb rc phi y P hc).1 s)
    obtain ⟨K, hK⟩ := hc.phi
    have e2 : (fun x => ((-2 * phi x) • (1 : Tab)) a b) = (fun w : ℝ => (-2 * (1 : Tab) a b) • w) ∘ phi := funext fun x => by
      simp only [Function.comp_apply, Matrix.smul_apply, smul_eq_mul]; ring
    rw [e2]; exact ⟨_, (lipschitzWith_smul _).comp hK⟩
  refine ⟨a, fun c lam kap mu u g h1 h2 h3 => ?_⟩
  obtain ⟨rb, rc, phi, y, P, hc, s, _, _, p⟩ := t6 c g h1 h2 h3
  have e : (fun x => rc x * u) = u • rc := funext fun x => mul_comm _ _
  exact ⟨rb, rc, phi, y, P, hc, a c lam kap mu rb rc _ phi y P hc (by rw [e]; exact hc.rc.smul u) s, p⟩

end LCC8
