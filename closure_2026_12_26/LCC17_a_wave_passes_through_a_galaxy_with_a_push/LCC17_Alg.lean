import LCC17_Statement
/-! Functions of w from 1 to 2 as one quantity that changes with place or time: slopes, smoothness, the sum over w, and how that sum dies away when the swings run apart. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
/-- the swings: w from 1 to 2 -/
abbrev Iw := Icc (1 : ℝ) 2
/-- even functions of the swing -/
abbrev Al := C(Iw, ℝ)
lemma l12 : (1 : ℝ) ≤ 2 := one_le_two
instance : Nonempty Iw := ⟨⟨1, le_rfl, l12⟩⟩
lemma acts (g : Al) : Continuous fun q : ℝ => g (projIcc 1 2 l12 q) := g.continuous.comp continuous_projIcc
/-- the sum over w -/
noncomputable def sw : Al →L[ℝ] ℝ := LinearMap.mkContinuous
  { toFun := fun g => ∫ q in (1 : ℝ)..2, g (projIcc 1 2 l12 q)
    map_add' := fun g h => intervalIntegral.integral_add ((acts g).intervalIntegrable _ _) ((acts h).intervalIntegrable _ _)
    map_smul' := fun c g => intervalIntegral.integral_const_mul c _ } 1 fun g => by
  have := intervalIntegral.norm_integral_le_of_norm_le_const (a := 1) (b := 2) (C := ‖g‖) (f := fun q => g (projIcc 1 2 l12 q)) fun q _ => g.norm_coe_le_norm _
  norm_num at this; simpa using this
lemma sw_e (g : Al) : sw g = ∫ q in (1 : ℝ)..2, g (projIcc 1 2 l12 q) := rfl
lemma sw_le (g : Al) : |sw g| ≤ ‖g‖ := by
  have := intervalIntegral.norm_integral_le_of_norm_le_const (a := 1) (b := 2) (C := ‖g‖) (f := fun q => g (projIcc 1 2 l12 q)) fun q _ => g.norm_coe_le_norm _
  rw [sw_e]; norm_num at this; exact this
/-- it changes with w no faster than M -/
def Ev (M : ℝ) (g : Al) : Prop := (∀ w, |g w| ≤ M) ∧ ∀ w w' : Iw, |g w - g w'| ≤ M * |(w : ℝ) - w'|
/-- RUNNING APART: the sum over w of g times a swing of pace x is no more than 5 M / x -/
lemma apart {M : ℝ} {g : Al} (h : Ev M g) {x : ℝ} (hx : 0 < x) (p : ℝ) : |∫ q in (1 : ℝ)..2, g (projIcc 1 2 l12 q) * Real.cos (x * q + p)| ≤ 5 * M / x := by
  set G : ℝ → ℝ := fun q => g (projIcc 1 2 l12 q) with hG
  have M0 : 0 ≤ M := (abs_nonneg _).trans (h.1 (Classical.arbitrary _))
  have cG : Continuous G := acts g
  have b : ∀ q, |G q| ≤ M := fun q => h.1 _
  set δ := Real.pi / x with hδ
  have d0 : 0 < δ := by have := Real.pi_pos; positivity
  have l : ∀ q, |G q - G (q + δ)| ≤ M * δ := fun q => by
    refine (h.2 _ _).trans (mul_le_mul_of_nonneg_left ?_ M0)
    have := (LipschitzWith.projIcc l12).dist_le_mul q (q + δ)
    rw [NNReal.coe_one, one_mul, Subtype.dist_eq, Real.dist_eq, Real.dist_eq] at this
    refine this.trans (le_of_eq ?_); rw [sub_add_cancel_left, abs_neg, abs_of_pos d0]
  have c1 : Continuous fun q => G q * Real.cos (x * q + p) := cG.mul (by fun_prop)
  have c2 : Continuous fun q => G (q + δ) * Real.cos (x * q + p) := (cG.comp (by fun_prop)).mul (by fun_prop)
  have ii : ∀ {f : ℝ → ℝ}, Continuous f → ∀ a b, IntervalIntegrable f volume a b := fun c a b => c.intervalIntegrable a b
  have s : ∫ q in (1 : ℝ)..2, G q * Real.cos (x * q + p) = -∫ q in (1 - δ)..(2 - δ), G (q + δ) * Real.cos (x * q + p) := by
    have := intervalIntegral.integral_comp_add_right (a := 1 - δ) (b := 2 - δ) (fun q => G q * Real.cos (x * q + p)) δ
    rw [sub_add_cancel, sub_add_cancel] at this
    rw [← this, ← intervalIntegral.integral_neg]
    refine intervalIntegral.integral_congr fun q _ => ?_
    have : x * (q + δ) + p = x * q + p + Real.pi := by rw [hδ]; field_simp; ring
    simp only [this, Real.cos_add_pi]; ring
  have t1 : |∫ q in (1 : ℝ)..2, (G q - G (q + δ)) * Real.cos (x * q + p)| ≤ M * δ := by
    have := intervalIntegral.norm_integral_le_of_norm_le_const (a := 1) (b := 2) (C := M * δ) (f := fun q => (G q - G (q + δ)) * Real.cos (x * q + p)) fun q _ => by
      rw [norm_mul]; exact (mul_le_mul (l q) (Real.abs_cos_le_one _) (abs_nonneg _) (by positivity)).trans (mul_one _).le
    norm_num at this; exact this
  have e : ∀ a, |∫ q in (a - δ)..a, G (q + δ) * Real.cos (x * q + p)| ≤ M * δ := fun a => by
    have := intervalIntegral.norm_integral_le_of_norm_le_const (a := a - δ) (b := a) (C := M) (f := fun q => G (q + δ) * Real.cos (x * q + p)) fun q _ => by
      rw [norm_mul]; exact (mul_le_mul (b _) (Real.abs_cos_le_one _) (abs_nonneg _) M0).trans (mul_one _).le
    rwa [sub_sub_cancel, abs_of_pos d0] at this
  have k : ∫ q in (1 - δ)..(2 - δ), G (q + δ) * Real.cos (x * q + p) = (∫ q in (1 - δ)..1, G (q + δ) * Real.cos (x * q + p)) + (∫ q in (1 : ℝ)..2, G (q + δ) * Real.cos (x * q + p)) - ∫ q in (2 - δ)..2, G (q + δ) * Real.cos (x * q + p) := by
    rw [intervalIntegral.integral_add_adjacent_intervals (ii c2 _ _) (ii c2 _ _), ← intervalIntegral.integral_add_adjacent_intervals (ii c2 (1 - δ) (2 - δ)) (ii c2 (2 - δ) 2)]; ring
  have k2 : ∫ q in (1 : ℝ)..2, (G q - G (q + δ)) * Real.cos (x * q + p) = (∫ q in (1 : ℝ)..2, G q * Real.cos (x * q + p)) - ∫ q in (1 : ℝ)..2, G (q + δ) * Real.cos (x * q + p) := by
    rw [← intervalIntegral.integral_sub (ii c1 _ _) (ii c2 _ _)]; exact intervalIntegral.integral_congr fun q _ => by ring
  have e1 := e 1; have e2 := e 2
  have f : |∫ q in (1 : ℝ)..2, G q * Real.cos (x * q + p)| ≤ 3 * (M * δ) / 2 := by
    rw [k2] at t1; rw [k] at s
    rw [abs_le] at t1 e1 e2 ⊢; constructor <;> linarith [t1.1, t1.2, e1.1, e1.2, e2.1, e2.2]
  refine f.trans ?_
  rw [hδ]; have : 3 * (M * (Real.pi / x)) / 2 = (3 * Real.pi / 2) * M / x := by ring
  rw [this]; have := Real.pi_lt_d2; gcongr; linarith
/-! ### slopes -/
/-- the value at w is a slope for every w: then so for all w at once -/
lemma cur_d {U : Set ℝ} (oU : IsOpen U) {V V' : ℝ → Al} (cV : ContinuousOn V' U) (d : ∀ u ∈ U, ∀ w, HasDerivAt (fun u => V u w) (V' u w) u) {u : ℝ} (hu : u ∈ U) : HasDerivAt V (V' u) u := by
  obtain ⟨ε, e0, hε⟩ := Metric.isOpen_iff.1 oU u hu
  have sub : ∀ y ∈ Metric.ball u ε, uIcc u y ⊆ U := fun y hy => ((convex_ball u ε).ordConnected.uIcc_subset (Metric.mem_ball_self e0) hy).trans hε
  have k := (intervalIntegral.integral_hasDerivAt_right (a := u) (b := u) (f := V') (by simp) (cV.stronglyMeasurableAtFilter oU u hu) (cV.continuousAt (oU.mem_nhds hu))).const_add (V u)
  refine k.congr_of_eventuallyEq ?_
  filter_upwards [Metric.ball_mem_nhds u e0] with y hy
  have I : IntervalIntegrable V' volume u y := (cV.mono (sub y hy)).intervalIntegrable
  ext w
  have := (ContinuousMap.evalCLM ℝ w).intervalIntegral_comp_comm I
  rw [ContinuousMap.add_apply]
  change V y w = V u w + ContinuousMap.evalCLM ℝ w (∫ x in u..y, V' x)
  rw [← this]
  have q := intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun u => V u w) (f' := fun u => V' u w) (a := u) (b := y) (fun x hx => d x (sub y hy hx) w) ((((ContinuousMap.evalCLM ℝ w).continuous.comp_continuousOn cV).mono (sub y hy)).intervalIntegrable)
  change _ = _ + ∫ x in u..y, V' x w
  rw [q]; ring
/-- what solves a smooth law of slopes is smooth -/
lemma ode_cd {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {U : Set ℝ} (oU : IsOpen U) {V : ℝ → E} {Φ : ℝ × E → E} (d : ∀ u ∈ U, HasDerivAt V (Φ (u, V u)) u) (s : ∀ u ∈ U, ContDiffAt ℝ ∞ Φ (u, V u)) {u : ℝ} (hu : u ∈ U) : ContDiffAt ℝ ∞ V u := by
  have go : ∀ n : ℕ, ContDiffOn ℝ n V U := fun n => by
    induction n with
    | zero => exact contDiffOn_zero.2 fun u hu => (d u hu).continuousAt.continuousWithinAt
    | succ n ih =>
      rw [show ((n + 1 : ℕ) : WithTop ℕ∞) = (n : WithTop ℕ∞) + 1 by push_cast; rfl]
      refine (contDiffOn_succ_iff_deriv_of_isOpen oU).2 ⟨fun u hu => (d u hu).differentiableAt.differentiableWithinAt, fun h => by simp at h, ?_⟩
      refine ContDiffOn.congr (f := fun u => Φ (u, V u)) (fun u hu => ?_) fun u hu => (d u hu).deriv
      exact (((s u hu).of_le (by exact_mod_cast le_top)).comp u (contDiffAt_id.prodMk ((ih.contDiffAt (oU.mem_nhds hu))))).contDiffWithinAt
  exact (contDiffOn_infty.2 go).contDiffAt (oU.mem_nhds hu)
/-! ### the swings in time -/
/-- w -/
noncomputable def Wa : Al := ⟨fun w => w, continuous_subtype_val⟩
/-- the n-th slope in time of cos (w t) -/
noncomputable def Tn (n : ℕ) (t : ℝ) : Al := ⟨fun w => (w : ℝ) ^ n * Real.cos (w * t + n * (Real.pi / 2)), by fun_prop⟩
lemma Tn_e (n : ℕ) (t : ℝ) (w : Iw) : Tn n t w = (w : ℝ) ^ n * Real.cos (w * t + n * (Real.pi / 2)) := rfl
lemma jct {X : Type*} [TopologicalSpace X] {f : X → Iw → ℝ} (h : Continuous fun p : X × Iw => f p.1 p.2) (h' : ∀ x, Continuous (f x)) : Continuous fun x => (⟨f x, h' x⟩ : Al) :=
  (ContinuousMap.curry ⟨fun p : X × Iw => f p.1 p.2, h⟩).continuous
lemma Tn_ct (n : ℕ) : Continuous (Tn n) := jct (f := fun t (w : Iw) => (w : ℝ) ^ n * Real.cos (w * t + n * (Real.pi / 2))) (by fun_prop) fun _ => by fun_prop
lemma Tn_d (n : ℕ) (t : ℝ) : HasDerivAt (Tn n) (Tn (n + 1) t) t := by
  refine cur_d isOpen_univ (Tn_ct (n + 1)).continuousOn (fun t _ w => ?_) (mem_univ t)
  have := ((((hasDerivAt_id' t).const_mul (w : ℝ)).add_const ((n : ℝ) * (Real.pi / 2))).cos).const_mul ((w : ℝ) ^ n)
  refine this.congr_deriv ?_
  rw [Tn_e, show (w : ℝ) * t + ((n + 1 : ℕ) : ℝ) * (Real.pi / 2) = w * t + n * (Real.pi / 2) + Real.pi / 2 by push_cast; ring, Real.cos_add_pi_div_two]; ring
lemma Tn_cd (n : ℕ) : ContDiff ℝ ∞ (Tn n) := contDiff_infty.2 fun m => by
  induction m generalizing n with
  | zero => exact contDiff_zero.2 (Tn_ct n)
  | succ m ih =>
    rw [show ((m + 1 : ℕ) : WithTop ℕ∞) = (m : WithTop ℕ∞) + 1 by push_cast; rfl]
    refine contDiff_succ_iff_deriv.2 ⟨fun t => (Tn_d n t).differentiableAt, fun h => by simp at h, ?_⟩
    rw [show deriv (Tn n) = Tn (n + 1) from funext fun t => (Tn_d n t).deriv]; exact ih _
lemma Tn_b (n : ℕ) (t : ℝ) (w : Iw) : |Tn n t w| ≤ 2 ^ n := by
  rw [Tn_e, abs_mul, abs_of_nonneg (pow_nonneg (by linarith [w.2.1]) _)]
  calc (w : ℝ) ^ n * |Real.cos _| ≤ 2 ^ n * 1 := mul_le_mul (pow_le_pow_left₀ (by linarith [w.2.1]) w.2.2 n) (Real.abs_cos_le_one _) (abs_nonneg _) (by positivity)
    _ = _ := mul_one _
lemma Tn_n (n : ℕ) (t : ℝ) : ‖Tn n t‖ ≤ 2 ^ n := (ContinuousMap.norm_le _ (by positivity)).2 (Tn_b n t)
end LCC17
