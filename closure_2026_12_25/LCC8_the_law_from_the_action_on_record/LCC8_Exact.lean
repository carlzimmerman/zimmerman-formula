import LCC8_Clock
/-! V7 and V8: two equations of the action on record that hold at any strength of gravity. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC8
open LCC1 LCC2

lemma vol_cont {g : Space → Tab} (h1 : ∀ a b, ContDiff ℝ 1 fun x => g x a b) : Continuous fun x => vol (g x) :=
  continuous_iff_continuousAt.2 fun _ => ca_vol (continuousAt_pi.2 fun a => continuousAt_pi.2 fun b => (h1 a b).continuous.continuousAt)

lemma room_cont {g : Space → Tab} (h1 : ∀ a b, ContDiff ℝ 1 fun x => g x a b) (hd : ∀ x, (g x).det < 0) (hi : ∀ x, (g x)⁻¹ 0 0 < 0) : Continuous fun x => room (g x) := by
  have e : (fun x => room (g x)) = fun x => vol (g x) / lapse (g x) := funext fun x => by
    have := (lapse_pos (hi x)).ne'; rw [vol_room (hd x) (hi x)]; field_simp
  rw [e]; exact (vol_cont h1).div (lapse_c1 h1 hd hi).continuous fun x => (lapse_pos (hi x)).ne'

lemma once_grad {f : Space → ℝ} (h : Once f) : Continuous (gradient f) ∧ HasCompactSupport (gradient f) :=
  ⟨(InnerProductSpace.toDual ℝ Space).symm.continuous.comp (h.1.continuous_fderiv (by simp)), h.2.mono' ((subset_tsupport _).trans (grad_support f))⟩

/-- t A does not change to first order exactly if A = 0 -/
lemma line_still (A : ℝ) : HasDerivAt (fun t : ℝ => t * A) 0 0 ↔ A = 0 := by
  have h : HasDerivAt (fun t : ℝ => t * A) A 0 := by simpa using (hasDerivAt_id (0 : ℝ)).mul_const A
  exact ⟨fun k => h.unique k, fun k => by rw [k] at h ⊢; exact h⟩

theorem v7 : V7 := by
  intro mu c n rb rc u F h1 hd hi hy hP hB hX hr
  obtain ⟨B, hB⟩ := hB
  have l := lapse_c1 h1 hd hi
  have L0 := fun x => (lapse_pos (hi x)).ne'
  have cr := room_cont h1 hd hi
  let a : (Space → ℝ) → Space → ℝ := fun f x =>
    vol (F.h x) * (⟪F.P x, gradient f x⟫ + f x * ⟪F.P x, lean (F.h x) (still F.h x)⟫ + f x * n.nu) - rc x * (f x * lapse (F.h x))
  have lin : ∀ f, Once f → ∀ t x, act c n mu rb rc u { F with y := fun x => F.y x + t * f x } x - act c n mu rb rc u F x = t * a f x := fun f hf t x => by
    have g := grad_add t (hy x) (hf.1.differentiable (by simp) x)
    simp only [act, g, hX, id, inner_add_right, real_inner_smul_right, a]; ring
  have red : ∀ f, Once f → ∀ x, a f x = room (F.h x) * (⟪F.P x, gradient (fun z => lapse (F.h z) * f z) x⟫ + n.nu * (lapse (F.h x) * f x)) - rc x * (lapse (F.h x) * f x) := fun f hf x => by
    rw [grad_red (fun a b => (h1 a b).contDiffAt) (hd x).ne (hi x) (hf.1.differentiable (by simp) x), real_inner_smul_right, inner_add_right, real_inner_smul_right]
    simp only [a]; rw [vol_room (hd x) (hi x)]; ring
  have split : ∀ p, Once p → ∫ x, (room (F.h x) * (⟪F.P x, gradient p x⟫ + n.nu * p x) - rc x * p x) = (∫ x, room (F.h x) * (⟪F.P x, gradient p x⟫ + n.nu * p x)) - ∫ x, rc x * p x := fun p hp => by
    obtain ⟨g1, g2⟩ := once_grad hp
    have i1 := int_inner hP hB (V := fun x => room (F.h x) • gradient p x) ((cr.smul g1).integrable_of_hasCompactSupport g2.smul_left)
    have i2 : Integrable fun x => room (F.h x) * n.nu * p x := ((cr.mul continuous_const).mul hp.1.continuous).integrable_of_hasCompactSupport hp.2.mul_left
    refine integral_sub ((i1.add i2).congr (ae_of_all _ fun x => ?_)) (hr.integrable_smul_right_of_hasCompactSupport hp.1.continuous hp.2)
    simp only [Pi.add_apply, real_inner_smul_right]; ring
  have up : ∀ f, Once f → Once fun x => lapse (F.h x) * f x := fun f hf => ⟨l.mul hf.1, hf.2.mul_left⟩
  have dn : ∀ p, Once p → Once fun x => (lapse (F.h x))⁻¹ * p x := fun p hp => ⟨(l.inv L0).mul hp.1, hp.2.mul_left⟩
  have one : ∀ f, Once f → (HasDerivAt (fun t : ℝ => ∫ x, (act c n mu rb rc u { F with y := fun x => F.y x + t * f x } x - act c n mu rb rc u F x)) 0 0 ↔
      ∫ x, room (F.h x) * (⟪F.P x, gradient (fun z => lapse (F.h z) * f z) x⟫ + n.nu * (lapse (F.h x) * f x)) = ∫ x, rc x * (lapse (F.h x) * f x)) := fun f hf => by
    simp only [lin f hf, integral_const_mul]
    rw [line_still]; simp only [red f hf]; rw [split _ (up f hf), sub_eq_zero]
  constructor
  · intro h p hp
    have := (one _ (dn p hp)).1 (h _ (dn p hp))
    have e : (fun x => lapse (F.h x) * ((lapse (F.h x))⁻¹ * p x)) = p := funext fun x => by rw [← mul_assoc, mul_inv_cancel₀ (L0 x), one_mul]
    have e' : ∀ x, lapse (F.h x) * ((lapse (F.h x))⁻¹ * p x) = p x := congrFun e
    simpa only [e, e'] using this
  · intro h f hf
    exact (one f hf).2 (h _ (up f hf))

/-! ### push and pull at a place -/

/-- the flux with the index down, P_i = h_ij P^j -/
noncomputable def down (g : Tab) (P : Space) : Space := WithLp.toLp 2 fun i : Fin 3 => ∑ j : Fin 3, g i.succ j.succ * P j
lemma down_apply (g : Tab) (P : Space) (i : Fin 3) : down g P i = ∑ j : Fin 3, g i.succ j.succ * P j := rfl

lemma len_sq {g : Tab} {P : Space} (h : 0 < len g P) : len g P ^ 2 = ⟪down g P, P⟫ := by
  have e : ∑ i : Fin 3, ∑ j : Fin 3, g i.succ j.succ * P i * P j = ⟪down g P, P⟫ := by
    rw [inner3]; simp only [down_apply, Fin.sum_univ_three]; ring
  unfold len at h ⊢
  rw [Real.sq_sqrt (Real.sqrt_pos.1 h).le, e]

lemma len_slope {g : Tab} (hs : g.IsSymm) {P : Space} (Q : Space) (h : 0 < len g P) : HasDerivAt (fun t : ℝ => len g (P + t • Q)) (⟪down g P, Q⟫ / len g P) 0 := by
  have q : ∀ t : ℝ, ∑ i : Fin 3, ∑ j : Fin 3, g i.succ j.succ * (P + t • Q) i * (P + t • Q) j = len g P ^ 2 + t * (2 * ⟪down g P, Q⟫) + t ^ 2 * ⟪down g Q, Q⟫ := fun t => by
    have s := fun a b => hs.apply a b
    rw [len_sq h, inner3, inner3, inner3]; simp only [down_apply, Fin.sum_univ_three, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]
    rw [s (Fin.succ 0) (Fin.succ 1), s (Fin.succ 0) (Fin.succ 2), s (Fin.succ 1) (Fin.succ 2)]; ring
  have d : HasDerivAt (fun t : ℝ => len g P ^ 2 + t * (2 * ⟪down g P, Q⟫) + t ^ 2 * ⟪down g Q, Q⟫) (2 * ⟪down g P, Q⟫) 0 := by
    have a := ((hasDerivAt_id (0 : ℝ)).mul_const (2 * ⟪down g P, Q⟫)).const_add (len g P ^ 2)
    have b := ((hasDerivAt_id (0 : ℝ)).pow 2).mul_const ⟪down g Q, Q⟫
    exact (a.fun_add b).congr_deriv (by simp)
  have r := d.sqrt (by simp [h.ne'])
  have e : (fun t : ℝ => len g (P + t • Q)) = fun t => √(len g P ^ 2 + t * (2 * ⟪down g P, Q⟫) + t ^ 2 * ⟪down g Q, Q⟫) := funext fun t => by unfold len at q ⊢; rw [q t]
  rw [e]
  refine r.congr_deriv ?_
  simp only [zero_mul, add_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, Real.sqrt_sq h.le]
  have := h.ne'; field_simp

lemma energy_slope (c : Par) {g : Tab} (hs : g.IsSymm) {P : Space} (Q : Space) (h : 0 < len g P) :
    HasDerivAt (fun t : ℝ => c.W (len g (P + t • Q))) (⟪(c.slope (len g P) / len g P) • down g P, Q⟫) 0 := by
  have a := HasDerivAt.comp_of_eq (0 : ℝ) (c.W_deriv (len g P)) (len_slope hs Q h) (by simp)
  refine a.congr_deriv ?_
  rw [real_inner_smul_left]; ring

lemma pair_slope (P Q V : Space) : HasDerivAt (fun t : ℝ => ⟪P + t • Q, V⟫) ⟪V, Q⟫ 0 := by
  have e : (fun t : ℝ => ⟪P + t • Q, V⟫) = fun t => ⟪P, V⟫ + t * ⟪V, Q⟫ := funext fun t => by rw [inner_add_left, real_inner_smul_left, real_inner_comm V Q]
  rw [e]; simpa using ((hasDerivAt_id (0 : ℝ)).mul_const ⟪V, Q⟫).const_add ⟪P, V⟫

lemma go_slope {q : Space → ℝ} {x : Space} (h : DifferentiableAt ℝ q x) (v : Space) : HasDerivAt (fun t : ℝ => q (x + t • v)) ⟪gradient q x, v⟫ 0 := by
  have l : HasDerivAt (fun t : ℝ => x + t • v) v 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const v).const_add x
  have := HasFDerivAt.comp_hasDerivAt_of_eq (0 : ℝ) h.hasGradientAt.hasFDerivAt l (by simp)
  exact this.congr_deriv InnerProductSpace.toDual_apply_apply

/-- without shift the clock's rate is sqrt(-g_00) -/
lemma no_shift {g : Tab} (d : g.det ≠ 0) (h : ∀ i : Fin 3, g 0 i.succ = 0) : √(-(g 0 0)) = lapse g := by
  have a : ∑ a, g 0 a * g⁻¹ a 0 = 1 := by rw [← Matrix.mul_apply, Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.2 d), Matrix.one_apply_eq]
  rw [Fin.sum_univ_succ] at a
  simp only [h, zero_mul, Finset.sum_const_zero, add_zero] at a
  have e : g 0 0 = (g⁻¹ 0 0)⁻¹ := eq_inv_of_mul_eq_one_left a
  rw [e, lapse, ← inv_neg, Real.sqrt_inv, one_div]

/-- the inverse of the slice's metric takes the index up again -/
lemma up_down {g : Tab} (d : g.det ≠ 0) (h : ∀ i : Fin 3, g 0 i.succ = 0) (P : Space) (i : Fin 3) : ∑ j : Fin 3, g⁻¹ i.succ j.succ * down g P j = P i := by
  have a : ∀ k : Fin 3, ∑ j : Fin 3, g⁻¹ i.succ j.succ * g j.succ k.succ = if i = k then 1 else 0 := fun k => by
    have a : ∑ a, g⁻¹ i.succ a * g a k.succ = (1 : Tab) i.succ k.succ := by rw [← Matrix.mul_apply, Matrix.nonsing_inv_mul _ (isUnit_iff_ne_zero.2 d)]
    rw [Fin.sum_univ_succ, h, mul_zero, zero_add, Matrix.one_apply] at a
    simpa only [Fin.succ_inj] using a
  have b : ∑ j : Fin 3, g⁻¹ i.succ j.succ * down g P j = ∑ k : Fin 3, (∑ j : Fin 3, g⁻¹ i.succ j.succ * g j.succ k.succ) * P k := by
    simp only [down_apply, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun j _ => by ring
  rw [b]; simp [a]

section place
variable {h : Space → Tab} {x : Space} (h1 : ∀ a b, ContDiffAt ℝ 1 (fun z => h z a b) x) (d : (h x).det ≠ 0) (i : (h x)⁻¹ 0 0 < 0) (s0 : ∀ z, ∀ i : Fin 3, h z 0 i.succ = 0)
include h1 d i s0

lemma root_slope (v : Space) : HasDerivAt (fun t : ℝ => √(-(h (x + t • v) 0 0))) (lapse (h x) * ⟪lean (h x) (still h x), v⟫) 0 := by
  have a := go_slope ((cd_lapse h1 d i).differentiableAt (by simp)) v
  rw [lapse_grad h1 d i, real_inner_smul_left] at a
  refine a.congr_of_eventuallyEq ?_
  have c : ContinuousAt (fun t : ℝ => x + t • v) 0 := by fun_prop
  have n := near_det (fun a b => (h1 a b).continuousAt) d
  have := c.eventually (by simpa using n)
  exact this.mono fun t ht => no_shift ht (s0 _)
end place

theorem v8 : V8 := by
  intro mu c n rb rc u F x hs h1 hd i s0 pos hy hX hP hr hu fl pl
  have d := hd.ne
  have N0 := lapse_pos i
  have v0 : 0 < vol (F.h x) := Real.sqrt_pos.2 (by linarith)
  have l0 := pos _ hP
  set l := len (F.h x) (F.P x) with hl
  set s := c.slope l
  set A := lean (F.h x) (still F.h x) with hA
  -- the flux varied
  have e1 : gradient F.y x + F.y x • A - (s / l) • down (F.h x) (F.P x) = 0 := by
    refine ext_inner_right ℝ fun Q => ?_
    have k := (((pair_slope (F.P x) Q (gradient F.y x)).add ((pair_slope (F.P x) Q A).const_mul (F.y x))).sub (energy_slope c (hs x) Q l0)).const_mul (vol (F.h x))
    have k' := k.const_add (act c n mu rb rc u F x - vol (F.h x) * (⟪F.P x, gradient F.y x⟫ + F.y x * ⟪F.P x, A⟫ - c.W l))
    have z := (fl Q).unique (k'.congr_of_eventuallyEq (Eventually.of_forall fun t => by simp only [act, Pi.add_apply, Pi.sub_apply, hl, hA]; ring))
    rw [inner_sub_left, inner_add_left, real_inner_smul_left, inner_zero_left]
    exact (mul_eq_zero.1 z.symm).resolve_left v0.ne'
  -- the place varied
  have e2 : (1 + u x) • A + (gradient F.y x + F.y x • A) = 0 := by
    refine ext_inner_right ℝ fun v => ?_
    have dN : DifferentiableAt ℝ (fun z => lapse (F.h z)) x := (cd_lapse h1 d i).differentiableAt (by simp)
    have k2 := go_slope (dN.fun_mul hy) v
    rw [grad_red h1 d i hy, real_inner_smul_left] at k2
    have k := (((root_slope h1 d i s0 v).const_mul (1 + u x)).add k2).const_mul (-rc x)
    have k' := k.const_add (act c n mu rb rc u F x + rc x * ((1 + u x) * √(-(F.h x 0 0)) + F.y x * lapse (F.h x)))
    have z := (pl v).unique (k'.congr_of_eventuallyEq (Eventually.of_forall fun t => by simp only [act, Pi.add_apply, hX, id]; ring))
    rw [inner_add_left, real_inner_smul_left, inner_zero_left]
    have : -rc x * lapse (F.h x) ≠ 0 := mul_ne_zero (neg_ne_zero.2 hr) N0.ne'
    refine (mul_eq_zero.1 (?_ : -rc x * lapse (F.h x) * _ = 0)).resolve_left this
    rw [z]; ring
  have e3 : (1 + u x) • A = -((s / l) • down (F.h x) (F.P x)) := by
    rw [sub_eq_zero] at e1; rw [e1] at e2; exact eq_neg_of_add_eq_zero_left e2
  have e4 : ∀ j : Fin 3, (1 + u x) * A j = -(s / l * down (F.h x) (F.P x) j) := fun j => by
    have := congrArg (fun w : Space => w j) e3; simpa using this
  refine ⟨fun j => e4 j, ?_⟩
  have q : (1 + u x) ^ 2 * ∑ i : Fin 3, ∑ j : Fin 3, (F.h x)⁻¹ i.succ j.succ * A i * A j = s ^ 2 := by
    have q1 : (1 + u x) ^ 2 * ∑ i : Fin 3, ∑ j : Fin 3, (F.h x)⁻¹ i.succ j.succ * A i * A j =
        ∑ i : Fin 3, ((1 + u x) * A i) * ∑ j : Fin 3, (F.h x)⁻¹ i.succ j.succ * ((1 + u x) * A j) := by
      simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
    have q2 : ∀ i : Fin 3, ∑ j : Fin 3, (F.h x)⁻¹ i.succ j.succ * -(s / l * down (F.h x) (F.P x) j) = -(s / l * F.P x i) := fun i => by
      rw [← up_down d (s0 x) (F.P x) i, Finset.mul_sum, ← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun j _ => by ring
    rw [q1]; simp only [e4, q2]
    have q3 : ∑ i : Fin 3, -(s / l * down (F.h x) (F.P x) i) * -(s / l * F.P x i) = (s / l) ^ 2 * ⟪down (F.h x) (F.P x), F.P x⟫ := by
      rw [inner3, Fin.sum_univ_three]; ring
    rw [q3, ← len_sq l0, ← hl]; have := l0.ne'; field_simp
  have s1 : 0 ≤ s := c.slope_nonneg _
  rw [← Real.sqrt_sq hu.le, ← Real.sqrt_mul (sq_nonneg _), q, Real.sqrt_sq s1]

end LCC8
