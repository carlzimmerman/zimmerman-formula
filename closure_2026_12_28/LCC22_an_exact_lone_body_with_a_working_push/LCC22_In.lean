import LCC22_Statement
/-! THE PROFILE INSIDE THE MATTER, in closed form. ff is the root of 4 (1 - f)^2 (1 + t^2) = t^2 (1 + K f^2); everything else is made of it. -/
open Set Filter Topology
namespace LCC22
noncomputable def hy (t : ℝ) : ℝ := √(1 + t ^ 2)
noncomputable def wq (K t : ℝ) : ℝ := √(4 * (1 + K) + (4 + 3 * K) * t ^ 2)
noncomputable def ff (K t : ℝ) : ℝ := (4 + 3 * t ^ 2) / (4 + 4 * t ^ 2 + t * wq K t)
noncomputable def xx (K t : ℝ) : ℝ := √(1 + K * ff K t ^ 2)
/-- the slope of ff -/
noncomputable def f1 (K t : ℝ) : ℝ := -((xx K t / hy t) ^ 3 / (2 * (1 + K * ff K t)))
lemma hy_sq (t : ℝ) : hy t ^ 2 = 1 + t ^ 2 := Real.sq_sqrt (by positivity)
lemma hy_one (t : ℝ) : 1 ≤ hy t := Real.one_le_sqrt.2 (by nlinarith [sq_nonneg t])
lemma hy_c : Continuous hy := by unfold hy; fun_prop
lemma hy_D (t : ℝ) : HasDerivAt hy (t / hy t) t := by
  have a := (((hasDerivAt_id t).fun_pow 2).const_add 1).sqrt (by simp; positivity)
  refine HasDerivAt.congr_deriv (f := hy) a ?_
  simp only [id_eq]; unfold hy
  have : √(1 + t ^ 2) ≠ 0 := (Real.sqrt_pos.2 (by positivity)).ne'
  field_simp; norm_num
section
variable {K : ℝ} (hK : 0 < K ∧ K ≤ 5 / 4)
include hK
lemma wq_sq (t : ℝ) : wq K t ^ 2 = 4 * (1 + K) + (4 + 3 * K) * t ^ 2 := Real.sq_sqrt (by have := hK.1; positivity)
omit hK in
lemma wq_nn (t : ℝ) : 0 ≤ wq K t := Real.sqrt_nonneg _
lemma den_pos (t : ℝ) : 0 < 4 + 4 * t ^ 2 + t * wq K t := by
  have a := wq_sq hK t; obtain ⟨k0, k1⟩ := hK
  nlinarith [sq_nonneg (t + wq K t / 2), sq_nonneg t, mul_nonneg k0.le (sq_nonneg t), mul_nonneg (sub_nonneg.2 k1) (sq_nonneg t)]
lemma ff_pos (t : ℝ) : 0 < ff K t := div_pos (by positivity) (den_pos hK t)
lemma ff_c : Continuous (ff K) := by
  have n0 : ∀ t : ℝ, 4 + 4 * t ^ 2 + t * wq K t ≠ 0 := fun t => (den_pos hK t).ne'
  have w : Continuous (wq K) := by unfold wq; fun_prop
  unfold ff; fun_prop (disch := assumption)
lemma ff_one {t : ℝ} (h : 0 ≤ t) : ff K t ≤ 1 := by
  unfold ff; rw [div_le_one (den_pos hK t)]; nlinarith [mul_nonneg h (wq_nn (K := K) t), sq_nonneg t]
lemma ff_lt {t : ℝ} (h : 0 < t) : ff K t < 1 := by
  unfold ff; rw [div_lt_one (den_pos hK t)]; nlinarith [mul_nonneg h.le (wq_nn (K := K) t), pow_pos h 2]
lemma root (t : ℝ) : 4 * (1 - ff K t) ^ 2 * (1 + t ^ 2) = t ^ 2 * (1 + K * ff K t ^ 2) := by
  have a := wq_sq hK t; have d := (den_pos hK t).ne'
  have e : ff K t * (4 + 4 * t ^ 2 + t * wq K t) = 4 + 3 * t ^ 2 := div_mul_cancel₀ _ d
  refine mul_left_cancel₀ (pow_ne_zero 2 d) ?_
  generalize wq K t = W at *; generalize ff K t = f at *
  have e2 : (4 + 4 * t ^ 2 + t * W) ^ 2 * f ^ 2 = (4 + 3 * t ^ 2) ^ 2 := by rw [← e]; ring
  have e3 : (4 + 4 * t ^ 2 + t * W) ^ 2 * f = (4 + 3 * t ^ 2) * (4 + 4 * t ^ 2 + t * W) := by rw [← e]; ring
  linear_combination (4 * (1 + t ^ 2) - t ^ 2 * K) * e2 - 8 * (1 + t ^ 2) * e3 + ((4 + 3 * t ^ 2) * t ^ 2) * a
lemma xx_sq (t : ℝ) : xx K t ^ 2 = 1 + K * ff K t ^ 2 := Real.sq_sqrt (by have := hK.1; positivity)
lemma xx_one (t : ℝ) : 1 ≤ xx K t := Real.one_le_sqrt.2 (by have := mul_nonneg hK.1.le (sq_nonneg (ff K t)); linarith)
lemma xx_c : Continuous (xx K) := by have := ff_c hK; unfold xx; fun_prop
lemma xx_le {t : ℝ} (h : 0 ≤ t) : xx K t ≤ 3 / 2 := by
  have a := xx_sq hK t; have b := ff_one hK h; have c := ff_pos hK t; have o := xx_one hK t
  have : ff K t ^ 2 ≤ 1 := by nlinarith
  nlinarith [mul_le_mul hK.2 this (sq_nonneg _) (by norm_num : (0 : ℝ) ≤ 5 / 4)]
/-- the size of the step down from 1 -/
lemma root1 {t : ℝ} (h : 0 ≤ t) : 2 * hy t * (1 - ff K t) = t * xx K t := by
  have a := hy_one t; have b := ff_one hK h; have c := xx_one hK t
  have n1 : 0 ≤ 2 * hy t * (1 - ff K t) := mul_nonneg (by linarith) (by linarith)
  have n2 : 0 ≤ t * xx K t := mul_nonneg h (by linarith)
  refine (sq_eq_sq₀ n1 n2).1 ?_
  rw [mul_pow, mul_pow, mul_pow, hy_sq, xx_sq hK, ← root hK t]; ring
lemma one_f (t : ℝ) : 0 < 1 + K * ff K t := by have := mul_pos hK.1 (ff_pos hK t); linarith
lemma f1_c : Continuous (f1 K) := by
  have a := ff_c hK; have b := xx_c hK; have c := hy_c
  have n1 : ∀ t, hy t ≠ 0 := fun t => (zero_lt_one.trans_le (hy_one t)).ne'
  have n2 : ∀ t, 2 * (1 + K * ff K t) ≠ 0 := fun t => (mul_pos two_pos (one_f hK t)).ne'
  unfold f1; fun_prop (disch := assumption)
lemma ff_da (t : ℝ) : DifferentiableAt ℝ (ff K) t := by
  have n0 : 4 + 4 * t ^ 2 + t * wq K t ≠ 0 := (den_pos hK t).ne'
  have w : DifferentiableAt ℝ (wq K) t := by
    unfold wq; exact DifferentiableAt.sqrt (by fun_prop) (by have := hK.1; positivity)
  unfold ff; exact DifferentiableAt.fun_div (by fun_prop) (by fun_prop) n0
lemma ff_D {t : ℝ} (h : 0 < t) : HasDerivAt (ff K) (f1 K t) t := by
  have d := (ff_da hK t).hasDerivAt
  set g := deriv (ff K) t with hg
  refine d.congr_deriv ?_
  have l := (((d.const_sub 1).fun_pow 2).const_mul 4).fun_mul (((hasDerivAt_id t).fun_pow 2).const_add 1)
  have r := ((hasDerivAt_id t).fun_pow 2).fun_mul (((d.fun_pow 2).const_mul K).const_add 1)
  have e : (fun y => 4 * (1 - ff K y) ^ 2 * (1 + id y ^ 2)) = fun y => id y ^ 2 * (1 + K * ff K y ^ 2) := funext fun y => root hK y
  rw [e] at l
  have q := l.unique r
  simp only [id_eq] at q
  push_cast at q
  have q1 := root hK t; have q2 := root1 hK h.le; have q3 := xx_sq hK t; have q4 := hy_sq t
  have o := one_f hK t; have y1 := hy_one t; have x1 := xx_one hK t
  have f0 := ff_lt hK h
  have u0 : 0 < 1 - ff K t := by linarith
  -- the slope in terms of u = 1 - f
  have k1 : g * (t ^ 3 * (1 + K * ff K t)) = -4 * (1 - ff K t) ^ 3 := by
    linear_combination (-(t * (1 - ff K t) / 2)) * q + ((1 - ff K t) - g * t) * q1
  have k2 : 8 * hy t ^ 3 * (1 - ff K t) ^ 3 = t ^ 3 * xx K t ^ 3 := by
    have := congrArg (fun v : ℝ => v ^ 3) q2; linear_combination this
  have y0 : hy t ≠ 0 := (zero_lt_one.trans_le y1).ne'
  refine mul_right_cancel₀ (mul_pos (pow_pos h 3) o).ne' (k1.trans ?_)
  unfold f1
  have o' := o.ne'
  generalize 1 + K * ff K t = P at o' ⊢
  field_simp
  linear_combination -k2
end
end LCC22
