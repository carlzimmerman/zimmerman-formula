import LCC3_Expand
/-! Worlds of flat sheets at rest: the geometry of the metric diag(-n^2, X, Z, Z) whose slopes lie along the height e 1 alone (-2 n^2 a, 2 X p, 2 Z q, 2 Z q), and the first change of gravity's part of the action about it, all ten parts of the metric free (after LCC18_Uni1, which has slopes in time). H: the change of the metric, K: its slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3

/-- the metric of a resting sheet world, its inverse on the diagonal, its slopes, Christoffel's symbols -/
def sg (n X Z : ℝ) : Tab := Matrix.diagonal ![-n ^ 2, X, Z, Z]
noncomputable def si (n X Z : ℝ) (i : Fin 4) : ℝ := ![-1 / n ^ 2, 1 / X, 1 / Z, 1 / Z] i
def sk (n X Z a p q : ℝ) : Slopes := fun c i j => if c = 1 ∧ i = j then ![-2 * n ^ 2 * a, 2 * X * p, 2 * Z * q, 2 * Z * q] i else 0
noncomputable def sG (n X Z a p q : ℝ) (c i j : Fin 4) : ℝ :=
  if c = 1 then (if i = j then ![n ^ 2 * a / X, p, -(Z * q / X), -(Z * q / X)] i else 0) else if (i = 1 ∧ j = c) ∨ (j = 1 ∧ i = c) then ![a, 0, q, q] c else 0

lemma sg_apply (n X Z : ℝ) (i j : Fin 4) : sg n X Z i j = if i = j then ![-n ^ 2, X, Z, Z] i else 0 := by simp [sg, Matrix.diagonal]
lemma sg_det (n X Z : ℝ) : (sg n X Z).det = -(n ^ 2 * X * Z ^ 2) := by simp [sg, Matrix.det_diagonal, Fin.prod_univ_four]; ring

section
variable {n X Z : ℝ} (hn : 0 < n) (hX : 0 < X) (hZ : 0 < Z) {a p q : ℝ} {H : Tab} {K : Slopes}
include hn hX hZ

lemma sg_neg : (sg n X Z).det < 0 := by rw [sg_det]; have : 0 < n ^ 2 * X * Z ^ 2 := by positivity
                                        linarith
lemma sg_inv (i j : Fin 4) : (sg n X Z)⁻¹ i j = if i = j then si n X Z i else 0 := by
  have : (sg n X Z)⁻¹ = Matrix.diagonal (si n X Z) := by
    refine Matrix.inv_eq_left_inv ?_
    rw [sg, Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
    congr 1; funext i
    fin_cases i <;> simp [si, hn.ne', hX.ne', hZ.ne', neg_div]
  rw [this, Matrix.diagonal_apply]
lemma sg_i00 : (sg n X Z)⁻¹ 0 0 < 0 := by rw [sg_inv hn hX hZ]; simp [si, neg_div]; positivity
lemma sg_lapse : lapse (sg n X Z) = n := by
  rw [lapse, sg_inv hn hX hZ]
  have : -(if (0 : Fin 4) = 0 then si n X Z 0 else 0) = (1 / n) ^ 2 := by simp [si, neg_div]
  rw [this, Real.sqrt_sq (by positivity)]; simp
lemma sg_vol : vol (sg n X Z) = n * √X * Z := by
  rw [vol, sg_det, neg_neg, show n ^ 2 * X * Z ^ 2 = (n * Z) ^ 2 * X by ring, Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]; ring

lemma sgam {k : Slopes} (c i j : Fin 4) : Gam (sg n X Z) k c i j = 1 / 2 * (si n X Z c * (k i c j + k j c i - k c i j)) := by
  unfold Gam; simp only [sg_inv hn hX hZ, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
lemma sdinv {k : Slopes} (c i j : Fin 4) : dinv (sg n X Z) k c i j = -(si n X Z i * k c i j * si n X Z j) := by
  unfold dinv
  simp only [sg_inv hn hX hZ, ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_ite_eq, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
lemma sgam_sk (c i j : Fin 4) : Gam (sg n X Z) (sk n X Z a p q) c i j = sG n X Z a p q c i j := by
  have := hn.ne'; have := hX.ne'; have := hZ.ne'
  rw [sgam hn hX hZ]
  fin_cases c <;> fin_cases i <;> fin_cases j <;> simp [sk, sG, si] <;> field_simp
/-- the slices of a world at rest do not spread -/
lemma stheta : Theta (sg n X Z) (sk n X Z a p q) = 0 := by
  unfold Theta clock
  simp only [sgam_sk hn hX hZ, sdinv hn hX hZ, sg_inv hn hX hZ, sg_lapse hn hX hZ, Fin.sum_univ_four]
  simp [sk, sG, si]

lemma sinv_line (i j : Fin 4) : HasDerivAt (fun s : ℝ => (sg n X Z + s • H)⁻¹ i j) (-(si n X Z i * H i j * si n X Z j)) 0 := by
  have z : sg n X Z + (0 : ℝ) • H = sg n X Z := by simp
  have d : (sg n X Z + (0 : ℝ) • H).det ≠ 0 := by rw [z]; exact (sg_neg hn hX hZ).ne
  have h := line_cd (sg n X Z) H
  have a := ((cd_inv (g := fun s : ℝ => sg n X Z + s • H) (x := 0) (fun a b => h a b 0) d i j).differentiableAt (by simp)).hasDerivAt
  refine a.congr_deriv ?_
  have b := d_inv (g := fun s : ℝ => sg n X Z + s • H) (x := 0) (fun a b => h a b 0) d (1 : ℝ) i j
  have e : ∀ i j, fderiv ℝ (fun s : ℝ => (sg n X Z + s • H) i j) 0 1 = H i j := fun i j => (entry_line (sg n X Z) H i j 0).deriv
  change fderiv ℝ (fun s : ℝ => (sg n X Z + s • H)⁻¹ i j) 0 1 = _
  rw [b]
  simp only [e, z, sg_inv hn hX hZ, ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_ite_eq, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
/-- half the trace of the change -/
lemma svol_line : HasDerivAt (fun s : ℝ => vol (sg n X Z + s • H)) (vol (sg n X Z) * (1 / 2 * (-(H 0 0) / n ^ 2 + H 1 1 / X + (H 2 2 + H 3 3) / Z))) 0 := by
  have z : sg n X Z + (0 : ℝ) • H = sg n X Z := by simp
  have d : (sg n X Z + (0 : ℝ) • H).det < 0 := by rw [z]; exact sg_neg hn hX hZ
  have h := fun a b => (line_cd (sg n X Z) H a b 0).differentiableAt (by simp)
  have a := d_vol (g := fun s : ℝ => sg n X Z + s • H) (x := 0) h d (1 : ℝ)
  have b : HasDerivAt (fun s : ℝ => vol (sg n X Z + s • H)) (fderiv ℝ (fun s : ℝ => vol (sg n X Z + s • H)) 0 1) 0 := a.1.hasDerivAt
  refine b.congr_deriv ?_
  have e : ∀ i j, fderiv ℝ (fun s : ℝ => (sg n X Z + s • H) i j) 0 1 = H i j := fun i j => (entry_line (sg n X Z) H i j 0).deriv
  rw [a.2]
  simp only [e, z, sg_inv hn hX hZ, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true, Fin.sum_univ_four]
  simp [si]; left; ring
/-- the clock's rate -/
lemma slapse_line : HasDerivAt (fun s : ℝ => lapse (sg n X Z + s • H)) (-(H 0 0) / (2 * n)) 0 := by
  have z : sg n X Z + (0 : ℝ) • H = sg n X Z := by simp
  have i := sinv_line hn hX hZ (H := H) 0 0
  have v : -(sg n X Z + (0 : ℝ) • H)⁻¹ 0 0 = (1 / n) ^ 2 := by rw [z, sg_inv hn hX hZ]; simp [si, neg_div]
  have s := i.fun_neg.sqrt (by rw [v]; positivity)
  have r := (hasDerivAt_const (0 : ℝ) (1 : ℝ)).fun_div s (by rw [v, Real.sqrt_sq (by positivity)]; positivity)
  refine r.congr_deriv ?_
  rw [v, Real.sqrt_sq (by positivity)]
  have := hn.ne'
  simp [si]; field_simp
omit hn hX hZ in
/-- the change of Christoffel's symbols -/
noncomputable def sdG (n X Z a p q : ℝ) (H : Tab) (K : Slopes) (c i j : Fin 4) : ℝ :=
  si n X Z c * (1 / 2 * (K i c j + K j c i - K c i j) - ∑ d, H c d * sG n X Z a p q d i j)
lemma sgam_line (c i j : Fin 4) : HasDerivAt (fun s : ℝ => Gam (sg n X Z + s • H) (sk n X Z a p q + s • K) c i j) (sdG n X Z a p q H K c i j) 0 := by
  have k' := slope_line (sk n X Z a p q) K
  have r := (HasDerivAt.fun_sum (u := Finset.univ) fun d _ => (sinv_line hn hX hZ (H := H) c d).fun_mul (((k' i d j 0).fun_add (k' j d i 0)).fun_sub (k' d i j 0))).const_mul (1 / 2 : ℝ)
  refine r.congr_deriv ?_
  simp only [zero_smul, add_zero, sg_inv hn hX hZ, sdG, ← sgam_sk hn hX hZ, sgam hn hX hZ, Fin.sum_univ_four]
  fin_cases c <;> simp <;> ring
end
end LCC21
