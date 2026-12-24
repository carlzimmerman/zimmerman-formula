import LCC3_Even
/-! The first variation of gravity, clock and volume about uniform space, all ten parts of the metric free. H: the change of the metric, K: its slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC3
open LCC1 LCC2

section
variable {n r n' r' : ℝ} (hn : 0 < n) (hr : 0 < r) {H : Tab} {K : Slopes}

lemma entry_line (A H : Tab) (i j : Fin 4) (t : ℝ) : HasDerivAt (fun s : ℝ => (A + s • H) i j) (H i j) t := by
  have : HasDerivAt (fun s : ℝ => A i j + s * H i j) (H i j) t := by simpa using ((hasDerivAt_id t).mul_const (H i j)).const_add (A i j)
  exact this
lemma slope_line (A K : Slopes) (c i j : Fin 4) (t : ℝ) : HasDerivAt (fun s : ℝ => (A + s • K) c i j) (K c i j) t := entry_line (A c) (K c) i j t
lemma line_cd (A H : Tab) (i j : Fin 4) (t : ℝ) : ContDiffAt ℝ 1 (fun s : ℝ => (A + s • H) i j) t := by
  have : ContDiff ℝ 1 fun s : ℝ => A i j + s * H i j := by fun_prop
  exact this.contDiffAt

include hn hr

lemma inv_line (i j : Fin 4) : HasDerivAt (fun s : ℝ => (even n r + s • H)⁻¹ i j) (-(ev n r i * H i j * ev n r j)) 0 := by
  have z : even n r + (0 : ℝ) • H = even n r := by simp
  have d : (even n r + (0 : ℝ) • H).det ≠ 0 := by rw [z]; exact (even_neg hn hr).ne
  have h := line_cd (even n r) H
  have a := ((cd_inv (g := fun s : ℝ => even n r + s • H) (x := 0) (fun a b => h a b 0) d i j).differentiableAt (by simp)).hasDerivAt
  refine a.congr_deriv ?_
  have b := d_inv (g := fun s : ℝ => even n r + s • H) (x := 0) (fun a b => h a b 0) d (1 : ℝ) i j
  have e : ∀ i j, fderiv ℝ (fun s : ℝ => (even n r + s • H) i j) 0 1 = H i j := fun i j => (entry_line (even n r) H i j 0).deriv
  change fderiv ℝ (fun s : ℝ => (even n r + s • H)⁻¹ i j) 0 1 = _
  rw [b]
  simp only [e, z, even_inv hn hr, ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_ite_eq, Finset.sum_ite_eq', Finset.mem_univ, ite_true]

lemma vol_line : HasDerivAt (fun s : ℝ => vol (even n r + s • H)) (n * r ^ 3 * (1 / 2 * ∑ i, ev n r i * H i i)) 0 := by
  have z : even n r + (0 : ℝ) • H = even n r := by simp
  have d : (even n r + (0 : ℝ) • H).det < 0 := by rw [z]; exact even_neg hn hr
  have h := fun a b => (line_cd (even n r) H a b 0).differentiableAt (by simp)
  have a := d_vol (g := fun s : ℝ => even n r + s • H) (x := 0) h d (1 : ℝ)
  have b : HasDerivAt (fun s : ℝ => vol (even n r + s • H)) (fderiv ℝ (fun s : ℝ => vol (even n r + s • H)) 0 1) 0 := a.1.hasDerivAt
  refine b.congr_deriv ?_
  have e : ∀ i j, fderiv ℝ (fun s : ℝ => (even n r + s • H) i j) 0 1 = H i j := fun i j => (entry_line (even n r) H i j 0).deriv
  rw [a.2]
  simp only [e, z, even_vol hn hr, even_inv hn hr, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]

/-- the change of Christoffel's symbols -/
noncomputable def dGam (n r : ℝ) (H : Tab) (K : Slopes) (p q h : ℝ) (c i j : Fin 4) : ℝ :=
  ev n r c * (1 / 2 * (K i c j + K j c i - K c i j) - ∑ d, H c d * evG p q h d i j)

lemma gam_line (c i j : Fin 4) : HasDerivAt (fun s : ℝ => Gam (even n r + s • H) (evk n r n' r' + s • K) c i j)
    (dGam n r H K (n' / n) (r * r' / n ^ 2) (r' / r) c i j) 0 := by
  have k := slope_line (evk n r n' r') K
  have a := (HasDerivAt.fun_sum (u := Finset.univ) fun d _ => (inv_line hn hr (H := H) c d).fun_mul (((k i d j 0).fun_add (k j d i 0)).fun_sub (k d i j 0))).const_mul (1 / 2 : ℝ)
  refine a.congr_deriv ?_
  simp only [zero_smul, add_zero, even_inv hn hr, dGam, ← gam_even hn hr, gam_diag hn hr, Fin.sum_univ_four]
  fin_cases c <;> simp <;> ring

lemma lapse_line : HasDerivAt (fun s : ℝ => lapse (even n r + s • H)) (-(H 0 0) / (2 * n)) 0 := by
  have i0 := even_i00 hn hr
  have p : 0 < -((even n r + (0 : ℝ) • H)⁻¹ 0 0) := by simpa using i0
  have q := Real.sqrt_pos.2 p
  have a := (((inv_line hn hr (H := H) 0 0).fun_neg.sqrt p.ne').fun_inv q.ne')
  have b : (fun s : ℝ => lapse (even n r + s • H)) = fun s : ℝ => (√(-((even n r + s • H)⁻¹ 0 0)))⁻¹ := by funext s; simp [lapse]
  rw [b]
  refine a.congr_deriv ?_
  have s : √(-((even n r + (0 : ℝ) • H)⁻¹ 0 0)) = 1 / n := by
    rw [zero_smul, add_zero, even_inv hn hr]; simp [ev, Real.sqrt_inv, Real.sqrt_sq hn.le]
  rw [s]; simp [ev]; field_simp

lemma dinv_line (c i j : Fin 4) : HasDerivAt (fun s : ℝ => dinv (even n r + s • H) (evk n r n' r' + s • K) c i j)
    (-(ev n r i * K c i j * ev n r j) + ev n r i * H i j * ev n r j * (ev n r i * evk n r n' r' c i i + ev n r j * evk n r n' r' c j j)) 0 := by
  have k := slope_line (evk n r n' r') K
  have I := inv_line hn hr (H := H)
  have a := (HasDerivAt.fun_sum (u := Finset.univ) fun d _ => HasDerivAt.fun_sum (u := Finset.univ) fun e _ => ((I i d).fun_mul (k c d e 0)).fun_mul (I e j)).fun_neg
  refine a.congr_deriv ?_
  have o : ∀ c d e, d ≠ e → evk n r n' r' c d e = 0 := fun c d e h => by simp [evk, h]
  simp only [zero_smul, add_zero, even_inv hn hr, Fin.sum_univ_four]
  fin_cases i <;> fin_cases j <;> simp [o] <;> ring

variable (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i)
include hH hK

lemma lag_line : HasDerivAt (fun s : ℝ => Lag (even n r + s • H) (evk n r n' r' + s • K))
    ((r' / n + n' * r / n ^ 2) * (K 1 0 1 + K 2 0 2 + K 3 0 3) - 2 * r' / n * (K 0 1 1 + K 0 2 2 + K 0 3 3) + r' ^ 2 / (n * r) * (H 1 1 + H 2 2 + H 3 3)
      - 3 * r * r' ^ 2 / n ^ 3 * H 0 0) 0 := by
  have G := gam_line hn hr (H := H) (K := K) (n' := n') (r' := r')
  have I := inv_line hn hr (H := H)
  have a := (vol_line hn hr (H := H)).fun_mul (HasDerivAt.fun_sum (u := Finset.univ) fun a _ => HasDerivAt.fun_sum (u := Finset.univ) fun b _ => HasDerivAt.fun_sum (u := Finset.univ) fun c _ =>
    HasDerivAt.fun_sum (u := Finset.univ) fun d _ => (I a b).fun_mul (((G c a d).fun_mul (G d b c)).fun_sub ((G c a b).fun_mul (G d c d))))
  refine a.congr_deriv ?_
  simp only [zero_smul, add_zero, even_inv hn hr, even_vol hn hr, gam_even hn hr, ite_mul, zero_mul, Finset.sum_add_distrib]
  simp only [Fin.sum_univ_four]
  simp [evG, dGam, ev, Fin.sum_univ_four, hH 1 0, hH 2 0, hH 3 0, hH 2 1, hH 3 1, hH 3 2, hK _ 1 0, hK _ 2 0, hK _ 3 0, hK _ 2 1, hK _ 3 1, hK _ 3 2]
  field_simp; ring

lemma theta_line : HasDerivAt (fun s : ℝ => Theta (even n r + s • H) (evk n r n' r' + s • K))
    ((K 0 1 1 + K 0 2 2 + K 0 3 3) / (2 * n * r ^ 2) - (K 1 0 1 + K 2 0 2 + K 3 0 3) / (n * r ^ 2) - r' * (H 1 1 + H 2 2 + H 3 3) / (n * r ^ 3) + 3 * r' * H 0 0 / (2 * n ^ 3 * r)) 0 := by
  have G := gam_line hn hr (H := H) (K := K) (n' := n') (r' := r')
  have I := inv_line hn hr (H := H)
  have J := dinv_line hn hr (H := H) (K := K) (n' := n') (r' := r')
  have L := lapse_line hn hr (H := H)
  have a := (HasDerivAt.fun_sum (u := Finset.univ) fun a _ => (((((L.fun_pow 3).div_const 2).fun_mul (J a 0 0)).fun_neg).fun_mul (I a 0)).fun_sub (L.fun_mul (J a a 0))).fun_add
    (HasDerivAt.fun_sum (u := Finset.univ) fun a _ => HasDerivAt.fun_sum (u := Finset.univ) fun b _ => (G a a b).fun_mul (L.fun_mul (I b 0)).fun_neg)
  refine a.congr_deriv ?_
  simp only [zero_smul, add_zero, even_inv hn hr, even_lapse hn hr, gam_even hn hr, dinv_diag hn hr]
  simp only [Fin.sum_univ_four]
  simp [evG, dGam, ev, evk, Fin.sum_univ_four, hH 1 0, hH 2 0, hH 3 0, hK _ 1 0, hK _ 2 0, hK _ 3 0]
  field_simp; ring
end

end LCC3
