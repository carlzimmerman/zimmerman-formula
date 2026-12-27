import LCC13_Names
import LCC11_Point
/-! How root, h^ij and all that is made of a shape change when the shape goes along a curve. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD)
open LCC10 hiding Same Bump

section curve
variable {H : ℝ → Shape} {X h : Shape} {r0 : ℝ} (hH : ∀ i j, HasDerivAt (fun r => H r i j) (X i j) r0) (h0 : H r0 = h) (hd : 0 < (Matrix.of h).det)
include hH h0
lemma det_turn : HasDerivAt (fun r => (Matrix.of (H r)).det) (X 0 0 * h 1 1 * h 2 2 + h 0 0 * X 1 1 * h 2 2 + h 0 0 * h 1 1 * X 2 2 - (X 0 0 * h 1 2 * h 2 1 + h 0 0 * X 1 2 * h 2 1 + h 0 0 * h 1 2 * X 2 1)
    - (X 0 1 * h 1 0 * h 2 2 + h 0 1 * X 1 0 * h 2 2 + h 0 1 * h 1 0 * X 2 2) + (X 0 1 * h 1 2 * h 2 0 + h 0 1 * X 1 2 * h 2 0 + h 0 1 * h 1 2 * X 2 0)
    + (X 0 2 * h 1 0 * h 2 1 + h 0 2 * X 1 0 * h 2 1 + h 0 2 * h 1 0 * X 2 1) - (X 0 2 * h 1 1 * h 2 0 + h 0 2 * X 1 1 * h 2 0 + h 0 2 * h 1 1 * X 2 0)) r0 := by
  simp only [Matrix.det_fin_three, Matrix.of_apply]
  subst h0
  refine (((((((hH 0 0).mul (hH 1 1)).mul (hH 2 2)).sub (((hH 0 0).mul (hH 1 2)).mul (hH 2 1))).sub (((hH 0 1).mul (hH 1 0)).mul (hH 2 2))).add (((hH 0 1).mul (hH 1 2)).mul (hH 2 0))).add (((hH 0 2).mul (hH 1 0)).mul (hH 2 1))).sub (((hH 0 2).mul (hH 1 1)).mul (hH 2 0)) |>.congr_deriv ?_
  simp only [Pi.mul_apply]; ring
omit hH h0 in
/-- h^ij by the minors -/
lemma qi_minor (hd : 0 < (Matrix.of h).det) (i j : Fin 3) : qi h i j * (Matrix.of h).det = !![h 1 1 * h 2 2 - h 1 2 * h 2 1, -(h 0 1 * h 2 2) + h 0 2 * h 2 1, h 0 1 * h 1 2 - h 0 2 * h 1 1; -(h 1 0 * h 2 2) + h 1 2 * h 2 0, h 0 0 * h 2 2 - h 0 2 * h 2 0, -(h 0 0 * h 1 2) + h 0 2 * h 1 0; h 1 0 * h 2 1 - h 1 1 * h 2 0, -(h 0 0 * h 2 1) + h 0 1 * h 2 0, h 0 0 * h 1 1 - h 0 1 * h 1 0] i j := by
  unfold qi
  rw [Matrix.inv_def, Matrix.adjugate_fin_three, Matrix.smul_apply, smul_eq_mul, Ring.inverse_eq_inv', mul_right_comm, inv_mul_cancel₀ hd.ne', one_mul]
  rfl
include hd
lemma root_turn : HasDerivAt (fun r => √(Matrix.of (H r)).det) (√(Matrix.of h).det / 2 * ∑ i, ∑ j, qi h i j * X j i) r0 := by
  have a := (det_turn hH h0).sqrt (by rw [h0]; exact hd.ne')
  refine a.congr_deriv ?_
  rw [h0]
  have s0 := Real.sqrt_pos.2 hd
  have s1 : √(Matrix.of h).det * √(Matrix.of h).det = (Matrix.of h).det := Real.mul_self_sqrt hd.le
  have m := qi_minor hd
  rw [div_eq_iff (by positivity)]
  have e : √(Matrix.of h).det / 2 * (∑ i, ∑ j, qi h i j * X j i) * (2 * √(Matrix.of h).det) = ∑ i, ∑ j, qi h i j * (Matrix.of h).det * X j i := by
    calc _ = (√(Matrix.of h).det * √(Matrix.of h).det) * ∑ i, ∑ j, qi h i j * X j i := by ring
      _ = _ := by rw [s1, Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
  rw [e]; simp only [m, Fin.sum_univ_three]
  simp [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one]
  ring
lemma qi_turn (i j : Fin 3) : HasDerivAt (fun r => qi (H r) i j) (-∑ a, ∑ b, qi h i a * X a b * qi h b j) r0 := by
  -- h^ij is smooth along the curve, and H q = 1
  have hh : ∀ i j, ContinuousAt (fun r => H r i j) r0 := fun i j => (hH i j).continuousAt
  have near : ∀ᶠ r in 𝓝 r0, 0 < (Matrix.of (H r)).det := det_near hh (by rw [h0]; exact hd)
  have df : ∀ i j, DifferentiableAt ℝ (fun r => qi (H r) i j) r0 := fun i j => by
    have c := cd_qi (n := 1) (h := fun x : Shape => x) (x := h) (fun i j => by fun_prop) hd i j
    have p : HasDerivAt H X r0 := hasDerivAt_pi.2 fun i => hasDerivAt_pi.2 fun j => hH i j
    have c' : DifferentiableAt ℝ (fun x : Shape => qi x i j) (H r0) := by rw [h0]; exact c.differentiableAt (by simp)
    exact (c'.hasFDerivAt.comp_hasDerivAt r0 p).differentiableAt
  have one : ∀ a j, HasDerivAt (fun r => ∑ b, H r a b * qi (H r) b j) (∑ b, (X a b * qi h b j + h a b * deriv (fun r => qi (H r) b j) r0)) r0 := fun a j => by
    have := HasDerivAt.fun_sum (u := Finset.univ) fun b _ => (hH a b).mul (df b j).hasDerivAt
    rw [h0] at this; exact this
  have z : ∀ a j, ∑ b, (X a b * qi h b j + h a b * deriv (fun r => qi (H r) b j) r0) = 0 := fun a j => by
    refine (one a j).unique ((hasDerivAt_const r0 (if a = j then (1 : ℝ) else 0)).congr_of_eventuallyEq ?_)
    filter_upwards [near] with r hr
    rw [Fin.sum_univ_three]; exact (qi_inv hr).at a j
  have L : ∀ i b, ∑ a, qi h i a * h a b = if i = b then 1 else 0 := fun i b => by
    have : Matrix.of (qi h) * Matrix.of h = 1 := Matrix.nonsing_inv_mul _ (isUnit_iff_ne_zero.2 hd.ne')
    have := congrFun (congrFun this i) b
    rw [Matrix.mul_apply, Matrix.one_apply] at this; exact this
  refine (df i j).hasDerivAt.congr_deriv ?_
  have s : ∑ a, qi h i a * ∑ b, (X a b * qi h b j + h a b * deriv (fun r => qi (H r) b j) r0) = 0 := by simp only [z, mul_zero, Finset.sum_const_zero]
  have t : ∑ a, qi h i a * ∑ b, h a b * deriv (fun r => qi (H r) b j) r0 = deriv (fun r => qi (H r) i j) r0 := by
    simp only [Finset.mul_sum]; rw [Finset.sum_comm]
    have : ∀ b, ∑ a, qi h i a * (h a b * deriv (fun r => qi (H r) b j) r0) = (if i = b then 1 else 0) * deriv (fun r => qi (H r) b j) r0 := fun b => by rw [← L i b, Finset.sum_mul]; exact Finset.sum_congr rfl fun a _ => by ring
    simp only [this, ite_mul, one_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  simp only [Finset.sum_add_distrib, mul_add] at s
  rw [t] at s
  rw [eq_neg_iff_add_eq_zero, add_comm, ← s]
  congr 1
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun b _ => by ring
end curve
end LCC13
