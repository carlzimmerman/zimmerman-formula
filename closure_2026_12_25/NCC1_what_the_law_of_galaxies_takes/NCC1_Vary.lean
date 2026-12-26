import NCC1_Law
import Mathlib.LinearAlgebra.Matrix.Charpoly.Coeff
/-! G12: the energy and stress of the field, and of a stream, by varying the metric in their actions. -/
open MeasureTheory Set Filter Topology
namespace NCC1

/-- slopes of the entries of the inverse of g + t H -/
lemma inv_slope {g H : Tab} (hg : g.det ≠ 0) (a b : Fin 4) : HasDerivAt (fun t : ℝ => (g + t • H)⁻¹ a b) (-(g⁻¹ * H * g⁻¹) a b) 0 := by
  have cM : Continuous fun t : ℝ => g + t • H := continuous_const.add (continuous_id.smul continuous_const)
  have cd : Continuous fun t : ℝ => (g + t • H).det := cM.matrix_det
  have d0 : (g + (0 : ℝ) • H).det ≠ 0 := by simpa using hg
  have ci : ∀ a b, ContinuousAt (fun t : ℝ => (g + t • H)⁻¹ a b) 0 := fun a b => by
    have e : (fun t : ℝ => (g + t • H)⁻¹ a b) = fun t => (g + t • H).det⁻¹ * (g + t • H).adjugate a b := by
      funext t; rw [Matrix.inv_def]; simp [Ring.inverse_eq_inv']
    rw [e]
    exact (cd.continuousAt.inv₀ d0).mul (cM.matrix_adjugate.matrix_elem a b).continuousAt
  have c : ContinuousAt (fun t : ℝ => -((g + t • H)⁻¹ * (H * g⁻¹)) a b) 0 := by
    simp only [Matrix.mul_apply (M := (g + _ • H)⁻¹)]
    exact (tendsto_finsetSum _ fun k _ => (ci a k).mul continuousAt_const).neg
  rw [hasDerivAt_iff_tendsto_slope]
  have t := c.tendsto.mono_left (nhdsWithin_le_nhds (s := {(0 : ℝ)}ᶜ))
  simp only [zero_smul, add_zero, ← Matrix.mul_assoc] at t
  refine t.congr' ?_
  filter_upwards [(cd.continuousAt.eventually_ne d0).filter_mono nhdsWithin_le_nhds, self_mem_nhdsWithin] with t ht t0
  have t0' : t ≠ 0 := t0
  have key : (g + t • H)⁻¹ = g⁻¹ - t • ((g + t • H)⁻¹ * H * g⁻¹) := by
    have h1 : (g + t • H)⁻¹ * (g + t • H) = 1 := Matrix.nonsing_inv_mul _ (isUnit_iff_ne_zero.2 ht)
    have h2 : g * g⁻¹ = 1 := Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.2 hg)
    have h3 : (g + t • H)⁻¹ * (g + t • H) * g⁻¹ = (g + t • H)⁻¹ + t • ((g + t • H)⁻¹ * H * g⁻¹) := by
      rw [Matrix.mul_add, Matrix.add_mul, Matrix.mul_assoc _ g, h2, Matrix.mul_one, Matrix.mul_smul, Matrix.smul_mul]
    rw [h1, Matrix.one_mul] at h3
    exact eq_sub_of_add_eq h3.symm
  have k2 := congrFun (congrFun key a) b
  simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul] at k2
  rw [slope_def_field, sub_zero, zero_smul, add_zero, eq_div_iff t0']
  linarith

/-- slope of the determinant -/
lemma det_slope {g H : Tab} (hg : g.det ≠ 0) : HasDerivAt (fun t : ℝ => (g + t • H).det) (g.det * (g⁻¹ * H).trace) 0 := by
  have e : (fun t : ℝ => (g + t • H).det) = fun t => g.det * (1 + (g⁻¹ * H).trace * t + (Matrix.det (1 + (Polynomial.X : Polynomial ℝ) • (g⁻¹ * H).map Polynomial.C)).divX.divX.eval t * t ^ 2) := by
    funext t
    rw [← Matrix.det_one_add_smul, ← Matrix.det_mul, Matrix.mul_add, Matrix.mul_one, Matrix.mul_smul, ← Matrix.mul_assoc, Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.2 hg), Matrix.one_mul]
  rw [e]
  have p := (Matrix.det (1 + (Polynomial.X : Polynomial ℝ) • (g⁻¹ * H).map Polynomial.C)).divX.divX.hasDerivAt (0 : ℝ)
  have d := (((hasDerivAt_id' (0 : ℝ)).const_mul (g⁻¹ * H).trace).const_add 1).fun_add (p.fun_mul ((hasDerivAt_id' (0 : ℝ)).fun_pow 2))
  refine (d.const_mul g.det).congr_deriv ?_
  simp

lemma lagr_slope {G s : ℝ} {Q : ℝ → ℝ} (hQ : Fluid Q) (hs : 0 < s) : HasDerivAt (lagr G Q) (Q s / (4 * Real.pi * G)) s :=
  (intervalIntegral.integral_hasDerivAt_right (Q_int hQ hs.le) (hQ.cont.stronglyMeasurableAtFilter isOpen_Ioi s hs) (hQ.cont.continuousAt (isOpen_Ioi.mem_nhds hs))).div_const _

lemma four_sum (m : Tab) (F : ℝ) : ∑ a, ∑ b, ∑ c, ∑ d, m a c * m b d * (F * (if a = 1 ∧ b = 0 then 1 else if a = 0 ∧ b = 1 then -1 else 0)) * (F * (if c = 1 ∧ d = 0 then 1 else if c = 0 ∧ d = 1 then -1 else 0)) =
    2 * F ^ 2 * (m 0 0 * m 1 1 - m 0 1 * m 1 0) := by
  simp [Fin.sum_univ_four]; ring

theorem g12 : G12 := by
  refine ⟨?_, ?_⟩
  · intro G Q n l r q s H hG hQ hn hl hr hq hs hH g f
    have p0 := Real.pi_pos
    have dg : g.det = -(n * l * r * q) ^ 2 := by
      show (Matrix.diagonal _).det = _
      rw [Matrix.det_diagonal]; simp [Fin.prod_univ_four]; ring
    have w0 : 0 < n * l * r * q := by positivity
    have hg : g.det ≠ 0 := by rw [dg]; exact (neg_neg_of_pos (by positivity)).ne
    have gi : g⁻¹ = Matrix.diagonal ![-(1 / n ^ 2), 1 / l ^ 2, 1 / r ^ 2, 1 / q ^ 2] := by
      show (Matrix.diagonal _)⁻¹ = _
      rw [diag_inv (by intro i; fin_cases i <;> simp <;> positivity)]
      congr 1; funext i; fin_cases i <;> simp
    have st : ∀ m : Tab, strength m f = √(-((s * (n * l)) ^ 2 * (m⁻¹ 0 0 * m⁻¹ 1 1 - m⁻¹ 0 1 * m⁻¹ 1 0))) := fun m => by
      unfold strength
      rw [four_sum]; congr 1; ring
    have at0 : -((s * (n * l)) ^ 2 * (g⁻¹ 0 0 * g⁻¹ 1 1 - g⁻¹ 0 1 * g⁻¹ 1 0)) = s ^ 2 := by
      rw [gi]; simp; field_simp
    have s0 : strength g f = s := by rw [st, at0, Real.sqrt_sq hs.le]
    refine ⟨s0, ?_⟩
    -- slope of the strength
    have dP := (((inv_slope (H := H) hg 0 0).fun_mul (inv_slope (H := H) hg 1 1)).fun_sub ((inv_slope (H := H) hg 0 1).fun_mul (inv_slope (H := H) hg 1 0))).const_mul ((s * (n * l)) ^ 2)
    have dS : HasDerivAt (fun t : ℝ => strength (g + t • H) f) (s / 2 * (H 0 0 / n ^ 2 - H 1 1 / l ^ 2)) 0 := by
      have e : (fun t : ℝ => strength (g + t • H) f) = fun t => √(-((s * (n * l)) ^ 2 * ((g + t • H)⁻¹ 0 0 * (g + t • H)⁻¹ 1 1 - (g + t • H)⁻¹ 0 1 * (g + t • H)⁻¹ 1 0))) := funext fun t => st _
      rw [e]
      have := dP.fun_neg.sqrt (by simp only [zero_smul, add_zero]; rw [at0]; positivity)
      refine this.congr_deriv ?_
      simp only [zero_smul, add_zero]
      rw [at0, Real.sqrt_sq hs.le, gi]
      simp [Matrix.diagonal_mul, Matrix.mul_diagonal]
      field_simp; ring
    have dL : HasDerivAt (fun t : ℝ => lagr G Q (strength (g + t • H) f)) (Q s / (4 * Real.pi * G) * (s / 2 * (H 0 0 / n ^ 2 - H 1 1 / l ^ 2))) 0 := by
      have h1 : HasDerivAt (lagr G Q) (Q s / (4 * Real.pi * G)) (strength (g + (0 : ℝ) • H) f) := by rw [zero_smul, add_zero, s0]; exact lagr_slope hQ hs
      exact h1.comp (0 : ℝ) dS
    have dV : HasDerivAt (fun t : ℝ => √(-(g + t • H).det)) (n * l * r * q / 2 * (-(H 0 0 / n ^ 2) + H 1 1 / l ^ 2 + H 2 2 / r ^ 2 + H 3 3 / q ^ 2)) 0 := by
      have := (det_slope (H := H) hg).fun_neg.sqrt (by simp only [zero_smul, add_zero]; rw [dg, neg_neg]; positivity)
      refine this.congr_deriv ?_
      simp only [zero_smul, add_zero]
      rw [dg, neg_neg, Real.sqrt_sq w0.le, gi]
      simp [Matrix.trace, Fin.sum_univ_four, Matrix.diagonal_mul]
      field_simp
    refine (dV.fun_mul dL).congr_deriv ?_
    simp only [zero_smul, add_zero]
    rw [s0, dg, neg_neg, Real.sqrt_sq w0.le, gi]
    have ga : ∀ a b, g a b = Matrix.diagonal ![-n ^ 2, l ^ 2, r ^ 2, q ^ 2] a b := fun _ _ => rfl
    simp only [Matrix.mul_diagonal, Matrix.diagonal_mul, field, ga]
    generalize lagr G Q s = L
    generalize Q s / (4 * Real.pi * G) = P
    simp [Fin.sum_univ_four, Matrix.diagonal]
    field_simp; ring
  · intro g H U hU
    have e : (fun t : ℝ => -√(-∑ a, ∑ b, (g + t • H) a b * U a * U b)) = fun t => -√(1 - t * ∑ a, ∑ b, U a * U b * H a b) := by
      funext t
      have : ∑ a, ∑ b, (g + t • H) a b * U a * U b = (∑ a, ∑ b, g a b * U a * U b) + t * ∑ a, ∑ b, U a * U b * H a b := by
        rw [Finset.mul_sum, ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.mul_sum, ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun b _ => ?_
        simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]; ring
      rw [this, hU]; congr 2; ring
    rw [e]
    have d := (((hasDerivAt_const (0 : ℝ) (1 : ℝ)).fun_sub ((hasDerivAt_id' (0 : ℝ)).mul_const (∑ a, ∑ b, U a * U b * H a b))).sqrt (by simp)).fun_neg
    refine d.congr_deriv ?_
    simp; ring
end NCC1
