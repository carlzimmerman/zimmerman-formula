import LCC8_Limit
import LCC8_Exact
import LCC2_False
/-! F1 to F5: five altered statements, each proved false. The metric of the examples is Rindler's in other words: flat slices, a clock whose rate is exp(x_0). -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC8
open LCC1 LCC2

/-! ### the example -/
/-- the first direction -/
noncomputable def ee : Space := EuclideanSpace.single 0 1
noncomputable def rind (x : Space) : Tab := Matrix.diagonal ![-(Real.exp (x 0)) ^ 2, 1, 1, 1]

lemma rind_det (x : Space) : (rind x).det = -(Real.exp (x 0)) ^ 2 := by simp [rind, Matrix.det_diagonal, Fin.prod_univ_four]
lemma rind_neg (x : Space) : (rind x).det < 0 := by rw [rind_det]; have := Real.exp_pos (x 0); nlinarith
lemma rind_inv (x : Space) : (rind x)⁻¹ = Matrix.diagonal ![-((Real.exp (x 0)) ^ 2)⁻¹, 1, 1, 1] := by
  refine Matrix.inv_eq_left_inv ?_
  have := (Real.exp_pos (x 0)).ne'
  rw [rind, Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
  congr 1; funext i; fin_cases i <;> simp
lemma rind_i (x : Space) : (rind x)⁻¹ 0 0 < 0 := by
  rw [rind_inv]; have := Real.exp_pos (x 0)
  simp only [Matrix.diagonal_apply_eq, Matrix.cons_val_zero, Left.neg_neg_iff]; positivity
lemma rind_sym (x : Space) : (rind x).IsSymm := Matrix.isSymm_diagonal _
lemma rind_shift (x : Space) (i : Fin 3) : rind x 0 i.succ = 0 := Matrix.diagonal_apply_ne _ (Fin.succ_ne_zero i).symm
lemma rind_c1 (a b : Fin 4) : ContDiff ℝ 1 fun x => rind x a b := by
  have c : ContDiff ℝ 1 fun x : Space => x 0 := (EuclideanSpace.proj (0 : Fin 3) : Space →L[ℝ] ℝ).contDiff
  by_cases h : a = b
  · subst h; simp only [rind, Matrix.diagonal_apply_eq]
    fin_cases a
    · exact (c.exp.pow 2).neg
    all_goals exact contDiff_const
  · simp only [rind, Matrix.diagonal_apply_ne _ h]; exact contDiff_const
lemma rind_00 (x : Space) : rind x 0 0 = -(Real.exp (x 0)) ^ 2 := by simp [rind]
lemma rind_lapse (x : Space) : lapse (rind x) = Real.exp (x 0) := by
  rw [← no_shift (rind_neg x).ne (rind_shift x), rind_00, neg_neg, Real.sqrt_sq (Real.exp_pos _).le]
lemma rind_vol (x : Space) : vol (rind x) = Real.exp (x 0) := by unfold vol; rw [rind_det, neg_neg, Real.sqrt_sq (Real.exp_pos _).le]
lemma rind_room (x : Space) : room (rind x) = 1 := by
  have := vol_room (rind_neg x) (rind_i x)
  rw [rind_vol, rind_lapse] at this
  exact (mul_eq_left₀ (Real.exp_pos _).ne').1 this.symm

lemma first_grad (x : Space) : HasGradientAt (fun z : Space => z 0) ee x := by
  rw [hasGradientAt_iff_hasFDerivAt]
  have : (InnerProductSpace.toDual ℝ Space) ee = (EuclideanSpace.proj (0 : Fin 3) : Space →L[ℝ] ℝ) := by
    ext v; rw [InnerProductSpace.toDual_apply_apply, ee, EuclideanSpace.inner_single_left]; simp
  rw [this]; exact (EuclideanSpace.proj (0 : Fin 3) : Space →L[ℝ] ℝ).hasFDerivAt

lemma rate_grad (x : Space) : gradient (fun z : Space => Real.exp (z 0)) x = Real.exp (x 0) • ee := by
  apply HasGradientAt.gradient
  have := (first_grad x).hasFDerivAt.exp
  rw [hasGradientAt_iff_hasFDerivAt, map_smul]; exact this

lemma rind_lean (x : Space) : lean (rind x) (still rind x) = ee := by
  have a := lapse_grad (fun a b => (rind_c1 a b).contDiffAt) (rind_neg x).ne (rind_i x)
  simp only [rind_lapse] at a
  rw [rate_grad] at a
  exact (smul_right_injective Space (Real.exp_pos (x 0)).ne' a).symm

lemma rind_down (x P : Space) : down (rind x) P = P := by
  ext i; rw [down_apply, Finset.sum_eq_single i]
  · have : rind x i.succ i.succ = 1 := by fin_cases i <;> simp [rind]
    rw [this, one_mul]
  · intro j _ hj; rw [rind, Matrix.diagonal_apply_ne _ fun h => hj (Fin.succ_injective _ h).symm, zero_mul]
  · simp

lemma rind_len (x P : Space) : len (rind x) P = ‖P‖ := by
  have : ∑ i : Fin 3, ∑ j : Fin 3, rind x i.succ j.succ * P i * P j = ⟪down (rind x) P, P⟫ := by
    rw [inner3]; simp only [down_apply, Fin.sum_univ_three]; ring
  rw [len, this, rind_down, real_inner_self_eq_norm_sq, Real.sqrt_sq (norm_nonneg _)]

lemma ee_self : ⟪ee, ee⟫ = 1 := by simp [ee]
lemma ee_norm : ‖ee‖ = 1 := by simp [ee]

/-! ### F1 -/
theorem not_f1 : ¬ F1 := fun h => by
  have := h ex ⟨0, 0, 0, 0⟩ 0 0 0 ⟨rind, fun _ => 0, fun _ => ee, id⟩ ⟨rind, fun _ => 1, fun _ => ee, id⟩ 0
  have g : ∀ a : ℝ, gradient (fun _ : Space => a) 0 = 0 := fun a => by unfold gradient; rw [fderiv_const_apply, map_zero]
  simp only [act, rel, g, rind_lean, rind_vol, ee_self, Pi.zero_apply, zero_mul, sub_zero, mul_zero, zero_div, add_zero, one_mul] at this
  norm_num at this

/-! ### F2 -/
/-- a hump, one round the middle -/
noncomputable def hump : ContDiffBump (0 : Space) := ⟨1, 2, one_pos, one_lt_two⟩
lemma hump_once : Once hump := ⟨hump.contDiff, hump.hasCompactSupport⟩
lemma hump_test : Par.Test hump := ⟨hump.contDiff, hump.hasCompactSupport⟩

lemma along_none {f : Space → ℝ} (hf : Once f) : ∫ x, ⟪ee, gradient f x⟫ = 0 := by
  have := (no_net_slope hf.1 hf.2 ee).2
  rw [← this]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
  simp only [ee, grad_coord, EuclideanSpace.inner_single_left]; simp

theorem not_f2 : ¬ F2 := fun h => by
  have H := (h ex ⟨0, 0, 0, 0⟩ 0 (fun _ => 1) 0 ⟨rind, fun _ => 0, fun _ => -ee, id⟩ rind_c1 rind_neg rind_i (differentiable_const _) measurable_const
    ⟨1, fun _ => by rw [norm_neg, ee_norm]⟩ rfl (locallyIntegrable_const _)).1 (fun f hf => ?_) hump hump_once
  · simp only [rind_room, one_mul, inner_neg_left, zero_mul, add_zero] at H
    rw [integral_neg, along_none hump_once, neg_zero] at H
    exact absurd H hump.integral_pos.ne
  · have k : Once fun x : Space => Real.exp (x 0) * f x := by
      have c : ContDiff ℝ 1 fun x : Space => x 0 := (EuclideanSpace.proj (0 : Fin 3) : Space →L[ℝ] ℝ).contDiff
      exact ⟨c.exp.mul hf.1, hf.2.mul_left⟩
    have gk : ∀ x, gradient (fun z : Space => Real.exp (z 0) * f z) x = Real.exp (x 0) • (gradient f x + f x • ee) := fun x => by
      have := grad_red (fun a b => (rind_c1 a b).contDiffAt) (rind_neg x).ne (rind_i x) (hf.1.differentiable (by simp) x)
      simpa only [rind_lapse, rind_lean] using this
    have e : ∀ t x, rel ex ⟨0, 0, 0, 0⟩ 0 (fun _ => 1) 0 { (⟨rind, fun _ => 0, fun _ => -ee, id⟩ : Fields) with y := fun x => 0 + t * f x } x
        - rel ex ⟨0, 0, 0, 0⟩ 0 (fun _ => 1) 0 ⟨rind, fun _ => 0, fun _ => -ee, id⟩ x = t * -⟪ee, gradient (fun z : Space => Real.exp (z 0) * f z) x⟫ := fun t x => by
      have g := grad_add t (differentiableAt_const (0 : ℝ) (x := x)) (hf.1.differentiable (by simp) x)
      have g0 : gradient (fun _ : Space => (0 : ℝ)) x = 0 := by unfold gradient; rw [fderiv_const_apply, map_zero]
      rw [g0, zero_add] at g
      simp only [rel, g, g0, gk, rind_vol, rind_lapse, id, Pi.zero_apply, inner_neg_left, real_inner_smul_right, inner_add_right, ee_self, inner_zero_right]; ring
    simp only [e, integral_const_mul]
    rw [line_still, integral_neg, along_none k, neg_zero]

/-! ### F3 -/
theorem not_f3 : ¬ F3 := fun h => by
  set p := Body.p0 ex 2 with hp
  have p0 : 0 < p := Body.p0_pos two_pos
  have sp : ex.slope p = 2 := Body.slope_p0 two_pos
  let y : Space → ℝ := fun z => 1 + (-2) * z 0
  have dy : ∀ x, DifferentiableAt ℝ y x := fun x => (((first_grad x).differentiableAt).const_mul _).const_add _
  have gy : ∀ x, gradient y x = (-2 : ℝ) • ee := fun x => by
    have := grad_add (-2) (differentiableAt_const (1 : ℝ) (x := x)) (first_grad x).differentiableAt
    have g0 : gradient (fun _ : Space => (1 : ℝ)) x = 0 := by unfold gradient; rw [fderiv_const_apply, map_zero]
    rw [g0, zero_add, (first_grad x).gradient] at this; exact this
  let F : Fields := ⟨rind, y, fun _ => (-p) • ee, id⟩
  have nP : ∀ x, len (rind x) ((-p) • ee) = p := fun x => by rw [rind_len, norm_smul, ee_norm, mul_one, norm_neg, Real.norm_of_nonneg p0.le]
  have eN : Real.exp ((0 : Space) 0) = 1 := by simp
  have e0 : ee ≠ 0 := by rw [← norm_ne_zero_iff, ee_norm]; exact one_ne_zero
  have H := (h ex ⟨0, 0, 0, 0⟩ 0 (fun _ => 1) 0 F 0 rind_sym (fun a b => (rind_c1 a b).contDiffAt) (rind_neg 0) (rind_i 0) rind_shift
    (fun q hq => by change 0 < len (rind 0) q; rw [rind_len]; exact norm_pos_iff.2 hq) (dy 0) rfl (smul_ne_zero (neg_ne_zero.2 p0.ne') e0) one_ne_zero (by simp)
    (fun Q => ?_) fun v => ?_).1 0
  · simp only [F, rind_lean, nP, sp] at H
    have a : ∑ j : Fin 3, rind 0 (Fin.succ 0) j.succ * ((-p) • ee) j = (-p) • ee 0 := by
      rw [← down_apply, rind_down]; rfl
    rw [a] at H
    simp only [ee, Pi.zero_apply, PiLp.single_apply, ite_true, smul_eq_mul] at H
    field_simp at H
    norm_num at H
  · have k := ((pair_slope ((-p) • ee) Q (gradient y 0)).fun_sub (energy_slope ex (rind_sym 0) (P := (-p) • ee) Q (by rw [nP]; exact p0))).const_mul (vol (rind 0))
    have k' := k.const_add (rel ex ⟨0, 0, 0, 0⟩ 0 (fun _ => 1) 0 F 0 - vol (rind 0) * (⟪(-p) • ee, gradient y 0⟫ - ex.W (len (rind 0) ((-p) • ee))))
    refine (k'.congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)).congr_deriv ?_
    · simp only [rel, F]; ring
    · rw [nP, sp, rind_down, gy, smul_smul, show 2 / p * -p = -2 by field_simp, sub_self, mul_zero]
  · have dN : DifferentiableAt ℝ (fun z => lapse (rind z)) 0 := (cd_lapse (fun a b => (rind_c1 a b).contDiffAt) (rind_neg 0).ne (rind_i 0)).differentiableAt (by simp)
    have k2 := go_slope (dN.fun_mul (dy 0)) v
    rw [grad_red (fun a b => (rind_c1 a b).contDiffAt) (rind_neg 0).ne (rind_i 0) (dy 0)] at k2
    have k := ((root_slope (fun a b => (rind_c1 a b).contDiffAt) (rind_neg 0).ne (rind_i 0) rind_shift v).fun_add k2).const_mul (-1)
    have k' := k.const_add (rel ex ⟨0, 0, 0, 0⟩ 0 (fun _ => 1) 0 F 0 + (√(-(rind 0 0 0)) + y 0 * lapse (rind 0)))
    refine (k'.congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)).congr_deriv ?_
    · simp only [rel, F, id, Pi.zero_apply]; ring
    · have y0 : y 0 = 1 := by simp [y]
      rw [rind_lean, rind_lapse, eN, gy, y0, one_smul, one_smul, one_mul, inner_add_left, real_inner_smul_left]; ring

/-! ### F4 -/
theorem not_f4 : ¬ F4 := fun h => by
  have c : ContDiff ℝ 1 fun x : Space => x 0 := (EuclideanSpace.proj (0 : Fin 3) : Space →L[ℝ] ℝ).contDiff
  have ck : ContDiff ℝ 1 fun x : Space => 1 / Real.exp (x 0) := contDiff_const.div c.exp fun x => (Real.exp_pos _).ne'
  obtain ⟨k, hk⟩ := h rind (fun x => 1 / Real.exp (x 0)) rind_c1 rind_neg rind_i ck ((v3 rind _ rind_c1 rind_neg rind_i ck).2 ⟨1, fun x => by rw [rind_lapse]⟩)
  have a := hk 0
  have b := hk ee
  have e1 : ee 0 = 1 := by simp [ee]
  rw [← a, e1] at b
  simp only [PiLp.zero_apply, Real.exp_zero, div_one] at b
  have : Real.exp 1 = 1 := by rw [div_eq_one_iff_eq (Real.exp_pos 1).ne'] at b; exact b.symm
  have := Real.add_one_lt_exp (one_ne_zero); linarith

/-! ### F5 -/
theorem not_f5 : ¬ F5 := fun h => by
  have h1 : ex.D0 < 1 := by norm_num [ex]
  obtain ⟨rb, rc, phi, y, P, hc, s, p⟩ := v6.2 ex 0 0 0 0 1 h1 (by rw [ex_edge]) (by norm_num [ex])
  have e : (fun x => pot ((-2 * phi x) • (1 : Tab))) = phi := funext fun x => pot_unit _
  have hs : ∀ x, ((-2 * phi x) • (1 : Tab)).IsSymm := fun x => by unfold Matrix.IsSymm; simp
  have hl : ∀ a b, ∃ K, LipschitzWith K fun x => ((-2 * phi x) • (1 : Tab)) a b := fun a b => by
    obtain ⟨K, hK⟩ := hc.phi
    have e2 : (fun x => ((-2 * phi x) • (1 : Tab)) a b) = (fun w : ℝ => (-2 * (1 : Tab) a b) • w) ∘ phi := funext fun x => by
      simp only [Function.comp_apply, Matrix.smul_apply, smul_eq_mul]; ring
    rw [e2]; exact ⟨_, (lipschitzWith_smul _).comp hK⟩
  have hc' : Par.Class rb rc (fun x => pot ((-2 * phi x) • (1 : Tab))) y P := by rw [e]; exact hc
  have hu : LocallyIntegrable fun x => rc x * (0 : ℝ) := by simpa using (locallyIntegrable_const (0 : ℝ) : LocallyIntegrable (fun _ : Space => (0 : ℝ)) volume)
  have off : ∀ᵐ x : Space, x ≠ 0 := Round.off_zero
  have U : ∀ᵐ x : Space, x ∈ (univ : Set Space) → rc x ≠ 0 ∧ ex.edge ≤ ‖gradient (fun z => pot ((-2 * phi z) • (1 : Tab))) x‖ := by
    filter_upwards [off] with x hx _
    rw [e, ex_edge, (p x hx).2.2]; exact ⟨(p x hx).2.1.ne', le_rfl⟩
  have a := h ex 0 0 0 rb rc (fun _ => 0) _ y P h1 hs hl hc' hu s univ isOpen_univ U hump hump_test (subset_univ _)
  have b := v5 ex 0 0 0 rb rc (fun _ => 0) _ y P h1 hs hl hc' hu s univ isOpen_univ U hump hump_test (subset_univ _)
  rw [b] at a
  have k : 0 < 4 * Real.pi * ex.G := ex.four_pi
  have i1 := int_mul hc.rb hump_test
  have i2 := int_mul hc.rc hump_test
  have z : ∫ x, rc x * hump x = 0 := by
    have : ∫ x, (rb x + rc x) * hump x = (∫ x, rb x * hump x) + ∫ x, rc x * hump x := by rw [← integral_add i1 i2]; exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
    rw [this] at a; nlinarith
  have n : 0 ≤ᵐ[volume] fun x => rc x * hump x := by filter_upwards [off] with x hx; exact mul_nonneg (p x hx).2.1.le hump.nonneg
  have z' := (integral_eq_zero_iff_of_nonneg_ae n i2).1 z
  have hz : ∀ᵐ x : Space, hump x = 0 := by
    filter_upwards [z', off] with x hx h0; exact (mul_eq_zero.1 hx).resolve_left (p x h0).2.1.ne'
  have : ∫ x, hump x = 0 := by rw [integral_congr_ae hz]; simp
  exact hump.integral_pos.ne' this

end LCC8
