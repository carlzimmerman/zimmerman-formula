import LCC21_Grav2
/-! GRAVITY'S PART of the action about a metric diag(-n^2, X, X, X) whose entries have slopes along all three axes and none in time: the first change under any symmetric change of all ten parts and of their slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3 LCC21

/-- the slopes: a c is the slope of ln n along axis c, p c half that of ln X -/
def bk (n X : ℝ) (a p : Fin 3 → ℝ) : Slopes := fun c i j => if i = j then ![-2 * n ^ 2 * ![0, a 0, a 1, a 2] c, 2 * X * ![0, p 0, p 1, p 2] c, 2 * X * ![0, p 0, p 1, p 2] c, 2 * X * ![0, p 0, p 1, p 2] c] i else 0
noncomputable def bG (n X : ℝ) (a p : Fin 3 → ℝ) (c i j : Fin 4) : ℝ :=
  ![![![0, a 0, a 1, a 2], ![a 0, 0, 0, 0], ![a 1, 0, 0, 0], ![a 2, 0, 0, 0]],
    ![![n ^ 2 * a 0 / X, 0, 0, 0], ![0, p 0, p 1, p 2], ![0, p 1, -p 0, 0], ![0, p 2, 0, -p 0]],
    ![![n ^ 2 * a 1 / X, 0, 0, 0], ![0, -p 1, p 0, 0], ![0, p 0, p 1, p 2], ![0, 0, p 2, -p 1]],
    ![![n ^ 2 * a 2 / X, 0, 0, 0], ![0, -p 2, 0, p 0], ![0, 0, -p 2, p 1], ![0, p 0, p 1, p 2]]] c i j

section
variable {n X : ℝ} (hn : 0 < n) (hX : 0 < X) {a p : Fin 3 → ℝ} {H : Tab} {K : Slopes}
include hn hX
lemma bgam (c i j : Fin 4) : Gam (sg n X X) (bk n X a p) c i j = bG n X a p c i j := by
  have := hn.ne'; have := hX.ne'
  rw [sgam hn hX hX]
  fin_cases c <;> fin_cases i <;> fin_cases j <;> simp [bk, bG, si] <;> field_simp
lemma btheta : Theta (sg n X X) (bk n X a p) = 0 := by
  unfold Theta clock
  simp only [bgam hn hX, sdinv hn hX hX, sg_inv hn hX hX, sg_lapse hn hX hX, Fin.sum_univ_four]
  simp [bk, bG, si]
omit hn hX in
noncomputable def bdG (n X : ℝ) (a p : Fin 3 → ℝ) (H : Tab) (K : Slopes) (c i j : Fin 4) : ℝ :=
  si n X X c * (1 / 2 * (K i c j + K j c i - K c i j) - ∑ d, H c d * bG n X a p d i j)
lemma bgam_line (c i j : Fin 4) : HasDerivAt (fun s : ℝ => Gam (sg n X X + s • H) (bk n X a p + s • K) c i j) (bdG n X a p H K c i j) 0 := by
  have k' := slope_line (bk n X a p) K
  have r := (HasDerivAt.fun_sum (u := Finset.univ) fun d _ => (sinv_line hn hX hX (H := H) c d).fun_mul (((k' i d j 0).fun_add (k' j d i 0)).fun_sub (k' d i j 0))).const_mul (1 / 2 : ℝ)
  refine r.congr_deriv ?_
  simp only [zero_smul, add_zero, sg_inv hn hX hX, bdG, ← bgam hn hX, sgam hn hX hX, Fin.sum_univ_four]
  fin_cases c <;> simp <;> ring

/-- the first change of the action's gravity part, for each unit of volume -/
noncomputable def bL (n X : ℝ) (a p : Fin 3 → ℝ) (H : Tab) (K : Slopes) : ℝ :=
  (2 * (a 0 * p 0 + a 1 * p 1 + a 2 * p 2) - (p 0 ^ 2 + p 1 ^ 2 + p 2 ^ 2)) / (n ^ 2 * X) * H 0 0
  - ((2 * a 0 * p 0 + (p 0 ^ 2 + p 1 ^ 2 + p 2 ^ 2)) * H 1 1 + (2 * a 1 * p 1 + (p 0 ^ 2 + p 1 ^ 2 + p 2 ^ 2)) * H 2 2 + (2 * a 2 * p 2 + (p 0 ^ 2 + p 1 ^ 2 + p 2 ^ 2)) * H 3 3
      + 2 * (a 0 * p 1 + a 1 * p 0) * H 1 2 + 2 * (a 0 * p 2 + a 2 * p 0) * H 1 3 + 2 * (a 1 * p 2 + a 2 * p 1) * H 2 3) / X ^ 2
  + ((3 * p 0 - a 0) * K 0 0 1 + (3 * p 1 - a 1) * K 0 0 2 + (3 * p 2 - a 2) * K 0 0 3) / (n ^ 2 * X)
  - 2 * (p 0 * K 1 0 0 + p 1 * K 2 0 0 + p 2 * K 3 0 0) / (n ^ 2 * X)
  + ((a 0 + p 0) * (K 1 2 2 + K 1 3 3) + (a 1 + p 1) * (K 2 1 1 + K 2 3 3) + (a 2 + p 2) * (K 3 1 1 + K 3 2 2)) / X ^ 2
  - ((a 1 + p 1) * K 1 1 2 + (a 2 + p 2) * K 1 1 3 + (a 0 + p 0) * K 2 1 2 + (a 2 + p 2) * K 2 2 3 + (a 0 + p 0) * K 3 1 3 + (a 1 + p 1) * K 3 2 3) / X ^ 2

set_option maxHeartbeats 3200000 in
lemma blag_line (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i) :
    HasDerivAt (fun s : ℝ => Lag (sg n X X + s • H) (bk n X a p + s • K)) (vol (sg n X X) * bL n X a p H K) 0 := by
  have h0 := hn.ne'; have h1 := hX.ne'
  have G := bgam_line hn hX (H := H) (K := K) (a := a) (p := p)
  have I := sinv_line hn hX hX (H := H)
  have r := (svol_line hn hX hX (H := H)).fun_mul (HasDerivAt.fun_sum (u := Finset.univ) fun a _ => HasDerivAt.fun_sum (u := Finset.univ) fun b _ => HasDerivAt.fun_sum (u := Finset.univ) fun c _ =>
    HasDerivAt.fun_sum (u := Finset.univ) fun d _ => (I a b).fun_mul (((G c a d).fun_mul (G d b c)).fun_sub ((G c a b).fun_mul (G d c d))))
  refine r.congr_deriv ?_
  simp only [zero_smul, add_zero, sg_inv hn hX hX, bgam hn hX, ite_mul, zero_mul, Finset.sum_add_distrib]
  generalize vol (sg n X X) = V
  simp only [Fin.sum_univ_four]
  simp [bG, bdG, bL, si, Fin.sum_univ_four, hH 1 0, hH 2 0, hH 3 0, hH 2 1, hH 3 1, hH 3 2, hK _ 1 0, hK _ 2 0, hK _ 3 0, hK _ 2 1, hK _ 3 1, hK _ 3 2]
  field_simp; ring
lemma bslip_at (c : Fin 4) : LCC19.Whole.slip (fun i j => sg n X X i j) (fun c i j => bk n X a p c i j) c / lapse (Matrix.of fun i j => sg n X X i j) = ![0, a 0, a 1, a 2] c := by
  have h0 := hn.ne'
  show lapse (sg n X X) ^ 3 / 2 * dinv (sg n X X) (bk n X a p) c 0 0 / lapse (sg n X X) = _
  rw [sdinv hn hX hX, sg_lapse hn hX hX]
  simp [bk, si]; field_simp
lemma bslip_line (c : Fin 4) : HasDerivAt (fun s : ℝ => LCC19.Whole.slip (fun i j => (sg n X X + s • H) i j) (fun c i j => (bk n X a p + s • K) c i j) c / lapse (Matrix.of fun i j => (sg n X X + s • H) i j))
    (![0, a 0, a 1, a 2] c * H 0 0 / n ^ 2 - K c 0 0 / (2 * n ^ 2)) 0 := by
  have h0 := hn.ne'
  have z : sg n X X + (0 : ℝ) • H = sg n X X := by simp
  have L := slapse_line hn hX hX (H := H)
  have k' := slope_line (bk n X a p) K
  have d := (HasDerivAt.fun_sum (u := Finset.univ) fun i _ => HasDerivAt.fun_sum (u := Finset.univ) fun j _ => ((sinv_line hn hX hX (H := H) 0 i).fun_mul (k' c i j 0)).fun_mul (sinv_line hn hX hX (H := H) j 0)).fun_neg
  have r := (((L.fun_pow 3).div_const 2).fun_mul d).fun_div L (by rw [z, sg_lapse hn hX hX]; exact h0)
  refine r.congr_deriv ?_
  simp only [zero_smul, add_zero, sg_lapse hn hX hX, sg_inv hn hX hX, Fin.sum_univ_four]
  simp [bk, si]; field_simp; ring
end
end LCC22
