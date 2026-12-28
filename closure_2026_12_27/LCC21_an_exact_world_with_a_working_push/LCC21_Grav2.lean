import LCC21_Grav
import LCC19_Whole
/-! Worlds of flat sheets at rest: the first change of gravity's own part of the action, and of the slope of the clock's rate. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3

section
variable {n X Z : ℝ} (hn : 0 < n) (hX : 0 < X) (hZ : 0 < Z) {a p q : ℝ} {H : Tab} {K : Slopes}
include hn hX hZ

lemma slag_line (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i) : HasDerivAt (fun s : ℝ => Lag (sg n X Z + s • H) (sk n X Z a p q + s • K))
    (vol (sg n X Z) * (-(q * (q - 2 * a)) / (n ^ 2 * X) * H 0 0 - q * (2 * a + q) / X ^ 2 * H 1 1 - q ^ 2 / (X * Z) * (H 2 2 + H 3 3)
      + (p + 2 * q - a) / (n ^ 2 * X) * K 0 0 1 - 2 * q / (n ^ 2 * X) * K 1 0 0 + (a + q) / (X * Z) * (K 1 2 2 + K 1 3 3) - (a + p) / (X * Z) * (K 2 1 2 + K 3 1 3))) 0 := by
  have h0 := hn.ne'; have h1 := hX.ne'; have h2 := hZ.ne'
  have G := sgam_line hn hX hZ (H := H) (K := K) (a := a) (p := p) (q := q)
  have I := sinv_line hn hX hZ (H := H)
  have r := (svol_line hn hX hZ (H := H)).fun_mul (HasDerivAt.fun_sum (u := Finset.univ) fun a _ => HasDerivAt.fun_sum (u := Finset.univ) fun b _ => HasDerivAt.fun_sum (u := Finset.univ) fun c _ =>
    HasDerivAt.fun_sum (u := Finset.univ) fun d _ => (I a b).fun_mul (((G c a d).fun_mul (G d b c)).fun_sub ((G c a b).fun_mul (G d c d))))
  refine r.congr_deriv ?_
  simp only [zero_smul, add_zero, sg_inv hn hX hZ, sgam_sk hn hX hZ, ite_mul, zero_mul, Finset.sum_add_distrib]
  generalize vol (sg n X Z) = V
  simp only [Fin.sum_univ_four]
  simp [sG, sdG, si, Fin.sum_univ_four, hH 1 0, hH 2 0, hH 3 0, hH 2 1, hH 3 1, hH 3 2, hK _ 1 0, hK _ 2 0, hK _ 3 0, hK _ 2 1, hK _ 3 1, hK _ 3 2]
  field_simp; ring

/-- the slope of the clock's rate over the rate, along the height -/
lemma slip_at (c : Fin 4) : LCC19.Whole.slip (fun i j => sg n X Z i j) (fun c i j => sk n X Z a p q c i j) c / lapse (Matrix.of fun i j => sg n X Z i j) = if c = 1 then a else 0 := by
  have h0 := hn.ne'
  show lapse (sg n X Z) ^ 3 / 2 * dinv (sg n X Z) (sk n X Z a p q) c 0 0 / lapse (sg n X Z) = _
  rw [sdinv hn hX hZ, sg_lapse hn hX hZ]
  by_cases hc : c = 1
  · simp [sk, si, hc]; field_simp
  · simp [sk, hc]
lemma slip_line (c : Fin 4) : HasDerivAt (fun s : ℝ => LCC19.Whole.slip (fun i j => (sg n X Z + s • H) i j) (fun c i j => (sk n X Z a p q + s • K) c i j) c / lapse (Matrix.of fun i j => (sg n X Z + s • H) i j))
    ((if c = 1 then a * H 0 0 / n ^ 2 else 0) - K c 0 0 / (2 * n ^ 2)) 0 := by
  have h0 := hn.ne'
  have z : sg n X Z + (0 : ℝ) • H = sg n X Z := by simp
  have L := slapse_line hn hX hZ (H := H)
  have k' := slope_line (sk n X Z a p q) K
  have d := (HasDerivAt.fun_sum (u := Finset.univ) fun i _ => HasDerivAt.fun_sum (u := Finset.univ) fun j _ => ((sinv_line hn hX hZ (H := H) 0 i).fun_mul (k' c i j 0)).fun_mul (sinv_line hn hX hZ (H := H) j 0)).fun_neg
  have r := (((L.fun_pow 3).div_const 2).fun_mul d).fun_div L (by rw [z, sg_lapse hn hX hZ]; exact h0)
  refine r.congr_deriv ?_
  simp only [zero_smul, add_zero, sg_lapse hn hX hZ, sg_inv hn hX hZ, Fin.sum_univ_four]
  by_cases hc : c = 1
  · simp [sk, si, hc]; field_simp; ring
  · simp [sk, si, hc]; field_simp
end
end LCC21
