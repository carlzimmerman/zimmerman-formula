import LCC3_Expand
/-! A universe that is the same at every place, clock's rate 1, its three lengths growing unequally: the geometry of the metric diag(-1, x 0, x 1, x 2), slopes 2 x i k i in time, and the first variation of gravity's part of the action about it, all ten parts of the metric free (after LCC3_Even, LCC3_Vary and LCC3_Gravity). H: the change of the metric, K: its slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18.Uni
open LCC1 LCC2 LCC3

/-- the metric -/
def dg (x : Fin 3 → ℝ) : Tab := Matrix.diagonal ![-1, x 0, x 1, x 2]
lemma dg_apply (x : Fin 3 → ℝ) (i j : Fin 4) : dg x i j = if i = j then ![-1, x 0, x 1, x 2] i else 0 := by simp [dg, Matrix.diagonal]
/-- the inverse, on the diagonal -/
noncomputable def di (x : Fin 3 → ℝ) (i : Fin 4) : ℝ := ![-1, 1 / x 0, 1 / x 1, 1 / x 2] i
/-- the slopes -/
def dk (x k : Fin 3 → ℝ) : Slopes := fun c i j => if c = 0 ∧ i = j then ![0, 2 * x 0 * k 0, 2 * x 1 * k 1, 2 * x 2 * k 2] i else 0
/-- Christoffel's symbols -/
noncomputable def dG (x k : Fin 3 → ℝ) (c i j : Fin 4) : ℝ :=
  if c = 0 then (if i = j then ![0, x 0 * k 0, x 1 * k 1, x 2 * k 2] i else 0) else if (i = 0 ∧ j = c) ∨ (j = 0 ∧ i = c) then ![0, k 0, k 1, k 2] c else 0

lemma dg_det (x : Fin 3 → ℝ) : (dg x).det = -(x 0 * x 1 * x 2) := by simp [dg, Matrix.det_diagonal, Fin.prod_univ_four]
lemma dg_symm (x : Fin 3 → ℝ) : (dg x).IsSymm := Matrix.isSymm_diagonal _

section
variable {x k : Fin 3 → ℝ} (hx : ∀ i, 0 < x i) {H : Tab} {K : Slopes}
include hx

lemma dg_neg : (dg x).det < 0 := by rw [dg_det]; have := mul_pos (mul_pos (hx 0) (hx 1)) (hx 2); linarith

lemma dg_inv (i j : Fin 4) : (dg x)⁻¹ i j = if i = j then di x i else 0 := by
  have h0 := (hx 0).ne'; have h1 := (hx 1).ne'; have h2 := (hx 2).ne'
  have : (dg x)⁻¹ = Matrix.diagonal (di x) := by
    refine Matrix.inv_eq_left_inv ?_
    rw [dg, Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
    congr 1; funext i
    fin_cases i <;> simp [di, h0, h1, h2]
  rw [this, Matrix.diagonal_apply]

lemma dg_i00 : (dg x)⁻¹ 0 0 < 0 := by rw [dg_inv hx]; simp [di]
lemma dg_lapse : lapse (dg x) = 1 := by rw [lapse, dg_inv hx]; simp [di]

lemma dgam {k : Slopes} (c i j : Fin 4) : Gam (dg x) k c i j = 1 / 2 * (di x c * (k i c j + k j c i - k c i j)) := by
  unfold Gam; simp only [dg_inv hx, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
lemma ddinv {k : Slopes} (c i j : Fin 4) : dinv (dg x) k c i j = -(di x i * k c i j * di x j) := by
  unfold dinv
  simp only [dg_inv hx, ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_ite_eq, Finset.sum_ite_eq', Finset.mem_univ, ite_true]

lemma dgam_dk (c i j : Fin 4) : Gam (dg x) (dk x k) c i j = dG x k c i j := by
  have h0 := (hx 0).ne'; have h1 := (hx 1).ne'; have h2 := (hx 2).ne'
  rw [dgam hx]
  fin_cases c <;> fin_cases i <;> fin_cases j <;> simp [dk, dG, di] <;> field_simp

/-- the slices spread by the sum of the three rates -/
lemma dtheta : Theta (dg x) (dk x k) = k 0 + k 1 + k 2 := by
  have h0 := (hx 0).ne'; have h1 := (hx 1).ne'; have h2 := (hx 2).ne'
  unfold Theta clock
  simp only [dgam_dk hx, ddinv hx, dg_inv hx, dg_lapse hx, Fin.sum_univ_four]
  simp [dk, dG, di]

lemma dinv_line' (i j : Fin 4) : HasDerivAt (fun s : ℝ => (dg x + s • H)⁻¹ i j) (-(di x i * H i j * di x j)) 0 := by
  have z : dg x + (0 : ℝ) • H = dg x := by simp
  have d : (dg x + (0 : ℝ) • H).det ≠ 0 := by rw [z]; exact (dg_neg hx).ne
  have h := line_cd (dg x) H
  have a := ((cd_inv (g := fun s : ℝ => dg x + s • H) (x := 0) (fun a b => h a b 0) d i j).differentiableAt (by simp)).hasDerivAt
  refine a.congr_deriv ?_
  have b := d_inv (g := fun s : ℝ => dg x + s • H) (x := 0) (fun a b => h a b 0) d (1 : ℝ) i j
  have e : ∀ i j, fderiv ℝ (fun s : ℝ => (dg x + s • H) i j) 0 1 = H i j := fun i j => (entry_line (dg x) H i j 0).deriv
  change fderiv ℝ (fun s : ℝ => (dg x + s • H)⁻¹ i j) 0 1 = _
  rw [b]
  simp only [e, z, dg_inv hx, ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_ite_eq, Finset.sum_ite_eq', Finset.mem_univ, ite_true]

lemma dvol_line : HasDerivAt (fun s : ℝ => vol (dg x + s • H)) (vol (dg x) * (1 / 2 * ∑ i, di x i * H i i)) 0 := by
  have z : dg x + (0 : ℝ) • H = dg x := by simp
  have d : (dg x + (0 : ℝ) • H).det < 0 := by rw [z]; exact dg_neg hx
  have h := fun a b => (line_cd (dg x) H a b 0).differentiableAt (by simp)
  have a := d_vol (g := fun s : ℝ => dg x + s • H) (x := 0) h d (1 : ℝ)
  have b : HasDerivAt (fun s : ℝ => vol (dg x + s • H)) (fderiv ℝ (fun s : ℝ => vol (dg x + s • H)) 0 1) 0 := a.1.hasDerivAt
  refine b.congr_deriv ?_
  have e : ∀ i j, fderiv ℝ (fun s : ℝ => (dg x + s • H) i j) 0 1 = H i j := fun i j => (entry_line (dg x) H i j 0).deriv
  rw [a.2]
  simp only [e, z, dg_inv hx, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]

omit hx in
/-- the change of Christoffel's symbols -/
noncomputable def ddG (x k : Fin 3 → ℝ) (H : Tab) (K : Slopes) (c i j : Fin 4) : ℝ :=
  di x c * (1 / 2 * (K i c j + K j c i - K c i j) - ∑ d, H c d * dG x k d i j)

lemma dgam_line (c i j : Fin 4) : HasDerivAt (fun s : ℝ => Gam (dg x + s • H) (dk x k + s • K) c i j) (ddG x k H K c i j) 0 := by
  have k' := slope_line (dk x k) K
  have a := (HasDerivAt.fun_sum (u := Finset.univ) fun d _ => (dinv_line' hx (H := H) c d).fun_mul (((k' i d j 0).fun_add (k' j d i 0)).fun_sub (k' d i j 0))).const_mul (1 / 2 : ℝ)
  refine a.congr_deriv ?_
  simp only [zero_smul, add_zero, dg_inv hx, ddG, ← dgam_dk hx, dgam hx, Fin.sum_univ_four]
  fin_cases c <;> simp <;> ring

variable (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i)
include hH hK

/-- the first variation of gravity's own part -/
lemma dlag_line : HasDerivAt (fun s : ℝ => Lag (dg x + s • H) (dk x k + s • K))
    (vol (dg x) * (-(k 0 * k 1 + k 0 * k 2 + k 1 * k 2) * H 0 0
      + (k 0 * k 1 + k 0 * k 2 - k 1 * k 2) / x 0 * H 1 1 + (k 0 * k 1 - k 0 * k 2 + k 1 * k 2) / x 1 * H 2 2 + (k 0 * k 2 + k 1 * k 2 - k 0 * k 1) / x 2 * H 3 3
      - (k 1 + k 2) / x 0 * K 0 1 1 - (k 0 + k 2) / x 1 * K 0 2 2 - (k 0 + k 1) / x 2 * K 0 3 3
      + (k 1 + k 2 - k 0) / x 0 * K 1 0 1 + (k 0 + k 2 - k 1) / x 1 * K 2 0 2 + (k 0 + k 1 - k 2) / x 2 * K 3 0 3)) 0 := by
  have h0 := (hx 0).ne'; have h1 := (hx 1).ne'; have h2 := (hx 2).ne'
  have G := dgam_line hx (H := H) (K := K) (k := k)
  have I := dinv_line' hx (H := H)
  have a := (dvol_line hx (H := H)).fun_mul (HasDerivAt.fun_sum (u := Finset.univ) fun a _ => HasDerivAt.fun_sum (u := Finset.univ) fun b _ => HasDerivAt.fun_sum (u := Finset.univ) fun c _ =>
    HasDerivAt.fun_sum (u := Finset.univ) fun d _ => (I a b).fun_mul (((G c a d).fun_mul (G d b c)).fun_sub ((G c a b).fun_mul (G d c d))))
  refine a.congr_deriv ?_
  simp only [zero_smul, add_zero, dg_inv hx, dgam_dk hx, ite_mul, zero_mul, Finset.sum_add_distrib]
  generalize vol (dg x) = V
  simp only [Fin.sum_univ_four]
  simp [dG, ddG, di, Fin.sum_univ_four, hH 1 0, hH 2 0, hH 3 0, hH 2 1, hH 3 1, hH 3 2, hK _ 1 0, hK _ 2 0, hK _ 3 0, hK _ 2 1, hK _ 3 1, hK _ 3 2]
  field_simp; ring

/-- the first variation of gravity, Lambda and rest mass, before anything is shifted by parts -/
lemma dgrav_line (w : Law) (h0 : w.lam = 0) (A : ℝ) :
    HasDerivAt (fun s : ℝ => grav w A (dg x + s • H) (dk x k + s • K))
      ((-(vol (dg x) * (k 0 * k 1 + k 0 * k 2 + k 1 * k 2)) + w.Lam * vol (dg x) + 8 * Real.pi * w.c.G * A) / (16 * Real.pi * w.c.G) * H 0 0
        + vol (dg x) / (16 * Real.pi * w.c.G) * ((k 0 * k 1 + k 0 * k 2 - k 1 * k 2 - w.Lam) / x 0 * H 1 1 + (k 0 * k 1 - k 0 * k 2 + k 1 * k 2 - w.Lam) / x 1 * H 2 2 + (k 0 * k 2 + k 1 * k 2 - k 0 * k 1 - w.Lam) / x 2 * H 3 3
          - (k 1 + k 2) / x 0 * K 0 1 1 - (k 0 + k 2) / x 1 * K 0 2 2 - (k 0 + k 1) / x 2 * K 0 3 3
          + (k 1 + k 2 - k 0) / x 0 * K 1 0 1 + (k 0 + k 2 - k 1) / x 1 * K 2 0 2 + (k 0 + k 1 - k 2) / x 2 * K 3 0 3)) 0 := by
  have h0' := (hx 0).ne'; have h1 := (hx 1).ne'; have h2 := (hx 2).ne'
  have G := w.c.hG
  have pi := Real.pi_pos
  have L := dlag_line hx hH hK (k := k)
  have V := dvol_line hx (H := H)
  have p : dg x 0 0 = -1 := by simp [dg_apply]
  have R := ((entry_line (dg x) H 0 0 0).fun_neg.sqrt (by rw [zero_smul, add_zero, p]; simp)).const_mul A
  have a := ((L.fun_sub (V.const_mul (2 * w.Lam))).div_const (16 * Real.pi * w.c.G)).fun_sub R
  have e : (fun s : ℝ => grav w A (dg x + s • H) (dk x k + s • K)) = fun s : ℝ =>
      (Lag (dg x + s • H) (dk x k + s • K) - 2 * w.Lam * vol (dg x + s • H)) / (16 * Real.pi * w.c.G) - A * √(-((dg x + s • H) 0 0)) := by
    funext s; unfold grav; rw [h0, zero_mul, sub_zero]
  rw [e]
  refine a.congr_deriv ?_
  simp only [zero_smul, add_zero, p, neg_neg, Real.sqrt_one, Fin.sum_univ_four]
  generalize vol (dg x) = V
  simp [di]
  field_simp; ring
end

section time
variable {X : Fin 3 → ℝ → ℝ} {k : Fin 3 → ℝ} {e : Event} (hX : ∀ i, HasDerivAt (X i) (2 * X i (e 0) * k i) (e 0))
include hX

lemma dg_time (i j : Fin 4) : HasDerivAt (fun t => dg (fun l => X l t) i j) (dk (fun l => X l (e 0)) k 0 i j) (e 0) := by
  simp only [dg_apply, dk, true_and]
  by_cases h : i = j
  · subst h
    simp only [ite_true]
    fin_cases i
    · simpa using hasDerivAt_const (e 0) (-1 : ℝ)
    · simpa using hX 0
    · simpa using hX 1
    · simpa using hX 2
  · simp only [h, ite_false]; exact hasDerivAt_const _ _

lemma dg_slopes : slopes (fun z : Event => dg fun l => X l (z 0)) e = dk (fun l => X l (e 0)) k := by
  funext c i j
  refine Fin.cases ?_ (fun m => ?_) c
  · exact timeD (φ := fun t => dg (fun l => X l t) i j) (dg_time hX i j)
  · rw [show dk (fun l => X l (e 0)) k m.succ i j = 0 by simp [dk, Fin.succ_ne_zero]]
    exact timeline (fun t => dg (fun l => X l t) i j) m e

lemma vary_dg {H : Event → Tab} (hH : ∀ i j, Differentiable ℝ fun e => H e i j) (s : ℝ) :
    slopes (fun e => dg (fun l => X l (e 0)) + s • H e) e = dk (fun l => X l (e 0)) k + s • slopes H e := by
  funext c i j
  have h1 := time_at (dg_time hX i j)
  have h2 := ((hH i j) e).hasFDerivAt.const_mul s
  have h3 : fderiv ℝ (fun z : Event => (dg (fun l => X l (z 0)) + s • H z) i j) e = _ := (h1.fun_add h2).fderiv
  have h4 : fderiv ℝ (fun z : Event => dg (fun l => X l (z 0)) i j) e (Pi.single c 1) = _ := congrFun (congrFun (congrFun (dg_slopes hX) c) i) j
  change fderiv ℝ (fun z : Event => (dg (fun l => X l (z 0)) + s • H z) i j) e (Pi.single c 1) = dk (fun l => X l (e 0)) k c i j + s * slopes H e c i j
  rw [h3, ← h4, h1.fderiv]; rfl
end time
end LCC18.Uni
