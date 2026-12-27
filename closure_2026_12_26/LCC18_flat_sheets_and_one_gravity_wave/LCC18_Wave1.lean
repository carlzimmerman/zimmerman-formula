import LCC18_Rate1
import LCC13_Two3
/-! What the action says when the two lengths along the sheets are changed against each other, at one event: neither push nor clock answers but by the slope of the wave. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18.Rate
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18
open LCC15.Rate (pt_t pt_x d_t d_x lane_pt' Fl' stay aa a0 a_sq a_c2 a_d hpos)
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up L3 Fl ga qi sD)

lemma tri_det (x y z : ℝ) : (Matrix.of (tri x y z)).det = x * y * z := by rw [Matrix.det_fin_three]; simp [tri]
lemma qi_tri {x y z : ℝ} (hx : x ≠ 0) (hy : y ≠ 0) (hz : z ≠ 0) : qi (tri x y z) = tri (1 / x) (1 / y) (1 / z) := by
  have : (Matrix.of (tri x y z))⁻¹ = Matrix.of (tri (1 / x) (1 / y) (1 / z)) := by
    refine Matrix.inv_eq_right_inv ?_
    ext i j; rw [Matrix.mul_apply, Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp [tri, hx, hy, hz]
  funext i j; unfold qi; rw [this]; rfl
section curved
variable {x y z p v u : ℝ} {s : Fin 4 → Shape} (h1 : s 1 = tri p v u) (h2 : s 2 = 0) (h3 : s 3 = 0)
include h1 h2 h3
lemma ga_tri (l i j : Fin 3) : ga (tri x y z) s l i j = ![![![x * p / 2, 0, 0], ![0, -(x * v) / 2, 0], ![0, 0, -(x * u) / 2]], ![![0, y * v / 2, 0], ![y * v / 2, 0, 0], ![0, 0, 0]], ![![0, 0, z * u / 2], ![0, 0, 0], ![z * u / 2, 0, 0]]] l i j := by
  have e1 : s (0 : Fin 3).succ = tri p v u := h1
  have e2 : s (1 : Fin 3).succ = 0 := h2
  have e3 : s (2 : Fin 3).succ = 0 := h3
  unfold ga; rw [Fin.sum_univ_three]
  fin_cases l <;> fin_cases i <;> fin_cases j <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, e1, e2, e3] <;> simp [tri] <;> ring
lemma L3_tri : L3 (tri x y z) s = x * y * z * v * u / 2 := by
  unfold L3; simp only [ga_tri h1 h2 h3, Fin.sum_univ_three]
  simp [tri]; ring
lemma Fl_tri : Fl (tri x y z) s 0 = -(x * (y * v + z * u)) := by
  unfold Fl; simp only [ga_tri h1 h2 h3, Fin.sum_univ_three]
  simp [tri]; ring
lemma Rest_tri {Lam N : ℝ} {n : Fin 3 → ℝ} (n1 : n 1 = 0) (n2 : n 2 = 0) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    Rest Lam N n (tri x y z) s = √(x * y * z) * (N * (v / y) * (u / z) / (2 * x) + n 0 * (v / y + u / z) / x - 2 * Lam * N) := by
  unfold Rest
  rw [qi_tri hx.ne' hy.ne' hz.ne', L3_tri h1 h2 h3, Fin.sum_univ_three, n1, n2, Fl_tri h1 h2 h3, tri_det]
  field_simp; ring
end curved

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
/-- the change of how the slice is curved when the lengths along the sheets go against each other: only the wave's slope stands in it -/
lemma Rest_wave {Lam N x y z p v u φ φ' : ℝ} {n : Fin 3 → ℝ} {s ds : Fin 4 → Shape} (n1 : n 1 = 0) (n2 : n 2 = 0) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z)
    (h1 : s 1 = tri p v u) (h2 : s 2 = 0) (h3 : s 3 = 0) (d1 : ds 1 = tri 0 (v * φ + y * φ') (-(u * φ + z * φ'))) (d2 : ds 2 = 0) (d3 : ds 3 = 0) :
    HasDerivAt (fun r : ℝ => Rest Lam N n (tri x y z + r • tri 0 (y * φ) (-(z * φ))) (s + r • ds)) (-(√(x * y * z) * N * φ' * (v / y - u / z) / (2 * x))) 0 := by
  have p1 : HasDerivAt (fun r : ℝ => 1 + r * φ) φ 0 := by simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const φ).const_add 1
  have p2 : HasDerivAt (fun r : ℝ => 1 - r * φ) (-φ) 0 := by simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const φ).const_sub 1
  have o1 : ∀ᶠ r in 𝓝 (0 : ℝ), 0 < 1 + r * φ := p1.continuousAt.eventually (lt_mem_nhds (by simp))
  have o2 : ∀ᶠ r in 𝓝 (0 : ℝ), 0 < 1 - r * φ := p2.continuousAt.eventually (lt_mem_nhds (by simp))
  have q : HasDerivAt (fun r : ℝ => r * φ') φ' 0 := by simpa using (hasDerivAt_id' (0 : ℝ)).mul_const φ'
  have a1 := (q.fun_div p1 (by simp)).const_add (v / y)
  have a2 := (q.fun_div p2 (by simp)).const_sub (u / z)
  have a0 := (((p1.fun_mul p2).const_mul (x * y * z)).sqrt (by simp; exact ⟨⟨hx.ne', hy.ne'⟩, hz.ne'⟩))
  have l := a0.fun_mul ((((a1.const_mul N).fun_mul a2).div_const (2 * x)).fun_add (((a1.fun_add a2).const_mul (n 0)).div_const x) |>.sub_const (2 * Lam * N))
  refine (l.congr_of_eventuallyEq ?_).congr_deriv ?_
  · filter_upwards [o1, o2] with r r1 r2
    have H : tri x y z + r • tri 0 (y * φ) (-(z * φ)) = tri x (y * (1 + r * φ)) (z * (1 - r * φ)) := by
      funext i j; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, tri]
      by_cases h : i = j
      · subst h; fin_cases i <;> simp <;> ring
      · simp [h]
    have D : (s + r • ds) 1 = tri p (v * (1 + r * φ) + r * (y * φ')) (u * (1 - r * φ) - r * (z * φ')) := by
      rw [Pi.add_apply, Pi.smul_apply, h1, d1]; funext i j; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, tri]
      by_cases h : i = j
      · subst h; fin_cases i <;> simp <;> ring
      · simp [h]
    rw [H, Rest_tri D (by rw [Pi.add_apply, Pi.smul_apply, h2, d2]; simp) (by rw [Pi.add_apply, Pi.smul_apply, h3, d3]; simp) n1 n2 hx (mul_pos hy r1) (mul_pos hz r2)]
    have e1 : (v * (1 + r * φ) + r * (y * φ')) / (y * (1 + r * φ)) = v / y + r * φ' / (1 + r * φ) := by field_simp
    have e2 : (u * (1 - r * φ) - r * (z * φ')) / (z * (1 - r * φ)) = u / z - r * φ' / (1 - r * φ) := by field_simp
    rw [e1, e2, show x * (y * (1 + r * φ)) * (z * (1 - r * φ)) = x * y * z * ((1 + r * φ) * (1 - r * φ)) by ring]
  · simp only [zero_mul, add_zero, sub_zero, mul_one, div_one, zero_div]
    field_simp; ring
end LCC18.Rate
