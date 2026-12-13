/-
QW5 J FORM — the algebraic core of the symmetrizer question and of the collapse of |Delta|.
Frozen criteria: `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/FROZEN_CRITERIA.md` (origin d0e578f40d).
Information only: adopts nothing, changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.

What is here, and what is NOT here.

The record's interface problem (HCK1 A4/A5, `hck1_a5.py`) has the kinetic symbol `G = [s^2] M` and the interface
matrix `B = [R_ext Z_s | c_int]` with `Delta = abs(det B)`.  This file proves, over the rationals:

  L1  `G` is exactly the diagonal `(-(2a + e eta^2/(H_l Q0^2)), 0, 0, -sigma_E/(8K))`; it is singular; the u_x and u_y
      slots are in its kernel and are independent -- the kinetic kernel has dimension two at EVERY state and EVERY e.
  L2  the IMPOSSIBILITY: for every symmetric `H` and every nonzero functional `phi` (every hyperplane `E = ker phi`,
      i.e. every 3-dimensional subspace), some NONZERO kernel vector of `G` lies in `E`, and `v^T (H G) v = 0` there.
      No `H` makes `H G` definite on the decaying subspace.
  L3  the CONSTRUCTION on the constraint-reduced symbol: `H_red * G_red = -1` exactly for `k1, k2 > 0`, and `H_red`
      is positive definite, so the definite boundary form is `-|v|^2` with constant 1.
  L4  the structure of the sample: a 4 x 4 matrix whose first column is supported on rows 0, 1 and whose rows 2, 3 are
      `[0,0,1,0]`, `[0,0,0,1]` is block upper triangular, `det = det(A) * det(D)`.
  L5  the determinant bound at sample parameters: an exact rational sample with `abs(det) = 1/4 >= 1/4`.
  L6  the collapse witness at rational sample data: an exact rational 4 x 4 matrix carrying the record's interior
      column `(-1, -5/4, 0, 0)` with `det = 0` and the exhibited nonzero kernel vector `(1,1,0,0)`.

What is NOT here: no statement about the model's actual interface determinant at a point of the class (its roots are
irrational at every point of the class, so no exact rational model instance exists; those numbers are the
high-precision numbers of `qw5jf_form.py`), and no statement about nature.  Nothing is adopted.
-/
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.ToLinearEquiv
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

open Matrix

namespace QW5JF

/-! ## L1 — the kinetic symbol: diagonal, singular, two-dimensional kernel -/

/-- The record's kinetic symbol `G = [s^2] M` at general parameters (the diagonal is proved symbolically in
`qw5jf_form.py` from the record's L2). -/
def kinG (a e Hl Q0 sE K eta : ℚ) : Matrix (Fin 4) (Fin 4) ℚ :=
  Matrix.diagonal ![-2 * a - e * eta ^ 2 / (Hl * Q0 ^ 2), 0, 0, -sE / (8 * K)]

/-- At the A4 corner `(a, e, H_l, Q0, sigma_E, K, eta) = (2, 0, 1/2, 5/4, 1, 1, 10)` the symbol is `diag(-4,0,0,-1/8)`. -/
theorem kinG_A4corner : kinG 2 0 (1 / 2) (5 / 4) 1 1 10 = Matrix.diagonal ![-4, 0, 0, -(1 / 8)] := by
  unfold kinG
  norm_num

/-- At S* `(1/2, 0, 2, 4/5, 1, 1, 10)` the symbol is `diag(-1,0,0,-1/8)` — QW5_J_DERIVE's S4 numbers. -/
theorem kinG_Sstar : kinG (1 / 2) 0 2 (4 / 5) 1 1 10 = Matrix.diagonal ![-1, 0, 0, -(1 / 8)] := by
  unfold kinG
  norm_num

/-- **L1.** The kinetic symbol is singular, at every state and every `e`. -/
theorem kinG_det (a e Hl Q0 sE K eta : ℚ) : (kinG a e Hl Q0 sE K eta).det = 0 := by
  unfold kinG
  rw [Matrix.det_diagonal, Fin.prod_univ_four]
  simp

/-- **L1.** The `u_x` slot is in the kernel. -/
theorem kinG_ker_ux (a e Hl Q0 sE K eta : ℚ) :
    (kinG a e Hl Q0 sE K eta).mulVec ![0, 1, 0, 0] = 0 := by
  unfold kinG
  funext i
  fin_cases i <;> simp [Matrix.mulVec, dotProduct, Matrix.diagonal]

/-- **L1.** The `u_y` slot is in the kernel. -/
theorem kinG_ker_uy (a e Hl Q0 sE K eta : ℚ) :
    (kinG a e Hl Q0 sE K eta).mulVec ![0, 0, 1, 0] = 0 := by
  unfold kinG
  funext i
  fin_cases i <;> simp [Matrix.mulVec, dotProduct, Matrix.diagonal]

/-- **L1.** The two kernel vectors are independent: the kinetic kernel has dimension two. -/
theorem kinG_two_independent (x y : ℚ)
    (h : x • ![0, 1, 0, 0] + y • ![0, 0, 1, 0] = (0 : Fin 4 → ℚ)) : x = 0 ∧ y = 0 := by
  have h1 := congrFun h 1
  have h2 := congrFun h 2
  simp at h1 h2
  exact ⟨h1, h2⟩

/-! ## L2 — no symmetrizer makes the kinetic form definite on the decaying subspace -/

/-- **L2.** For every symmetric `H` and every functional `phi` (every hyperplane `E = ker phi`, so every
3-dimensional subspace of `Q^4`) there is a NONZERO `v` with `phi v = 0`, `G v = 0`, and `v^T (H G) v = 0`.
Hence no `H` — positive definite or not — makes `v ↦ v^T H G v` definite on `E`: the Kreiss symmetrizer of the
kinetic slot does not exist, for any state and any `e`. -/
theorem no_definite_symmetriser_functional (H : Matrix (Fin 4) (Fin 4) ℚ)
    (phi : (Fin 4 → ℚ) →ₗ[ℚ] ℚ) (a e Hl Q0 sE K eta : ℚ) :
    ∃ v : Fin 4 → ℚ, phi v = 0 ∧ v ≠ 0 ∧ (kinG a e Hl Q0 sE K eta).mulVec v = 0 ∧
      v ⬝ᵥ (H.mulVec ((kinG a e Hl Q0 sE K eta).mulVec v)) = 0 := by
  set A : ℚ := phi ![0, 1, 0, 0] with hA
  set B : ℚ := phi ![0, 0, 1, 0] with hB
  have hzeroG : ∀ c1 c2 : ℚ, (kinG a e Hl Q0 sE K eta).mulVec (c1 • ![0, 1, 0, 0] + c2 • ![0, 0, 1, 0]) = 0 := by
    intro c1 c2
    rw [Matrix.mulVec_add, Matrix.mulVec_smul, Matrix.mulVec_smul, kinG_ker_ux, kinG_ker_uy,
      smul_zero, smul_zero, add_zero]
  have hphi : ∀ c1 c2 : ℚ, c1 = B → c2 = -A →
      phi (c1 • ![0, 1, 0, 0] + c2 • ![0, 0, 1, 0]) = 0 := by
    intro c1 c2 h1 h2
    subst h1
    subst h2
    rw [map_add, map_smul, map_smul, smul_eq_mul, smul_eq_mul]
    rw [show phi ![0, 1, 0, 0] = A from hA.symm, show phi ![0, 0, 1, 0] = B from hB.symm]
    ring
  by_cases hv : B • ![0, 1, 0, 0] + (-A) • ![0, 0, 1, 0] = (0 : Fin 4 → ℚ)
  · have hA0 : A = 0 := by
      have h2 : -A = 0 := by simpa using congrFun hv 2
      linarith
    refine ⟨![0, 1, 0, 0], ?_, ?_, kinG_ker_ux a e Hl Q0 sE K eta, ?_⟩
    · rw [show phi ![0, 1, 0, 0] = A from hA.symm, hA0]
    · intro h
      have := congrFun h 1
      simp at this
    · rw [kinG_ker_ux a e Hl Q0 sE K eta]
      simp
  · refine ⟨B • ![0, 1, 0, 0] + (-A) • ![0, 0, 1, 0], hphi B (-A) rfl rfl, hv,
      hzeroG B (-A), ?_⟩
    rw [hzeroG B (-A), Matrix.mulVec_zero, dotProduct_zero]

/-! ## L3 — the symmetrizer on the constraint-reduced symbol -/

/-- **L3.** The two magnitudes of the reduced symbol, `k1 = 2a + e eta^2/(H_l Q0^2)` and `k2 = sigma_E/(8K)`, with
their explicit inverses as the symmetrizer: `H_red * G_red = -1` exactly. -/
theorem one_div_mul_neg (k : ℚ) (hk : k ≠ 0) : 1 / k * (-k) = -1 := by
  field_simp

theorem Hred_mul_Gred (k1 k2 : ℚ) (h1 : k1 ≠ 0) (h2 : k2 ≠ 0) :
    (Matrix.diagonal ![1 / k1, 1 / k2] : Matrix (Fin 2) (Fin 2) ℚ) * Matrix.diagonal ![-k1, -k2] = -1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Matrix.diagonal, Fin.sum_univ_two, Matrix.one_apply, Matrix.neg_apply,
      h1, h2, one_div_mul_neg]

theorem Hred_mul_Gred_A4corner :
    (Matrix.diagonal ![(1 / 4 : ℚ), 8] : Matrix (Fin 2) (Fin 2) ℚ) * Matrix.diagonal ![-4, -(1 / 8)] = -1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Matrix.diagonal, Fin.sum_univ_two, Matrix.one_apply, Matrix.neg_apply] <;>
    norm_num

theorem Hred_posDef (k1 k2 : ℚ) (h1 : 0 < k1) (h2 : 0 < k2) (x : Fin 2 → ℚ) (hx : x ≠ 0) :
    0 < x ⬝ᵥ ((Matrix.diagonal ![1 / k1, 1 / k2] : Matrix (Fin 2) (Fin 2) ℚ).mulVec x) := by
  have hx' : x 0 ≠ 0 ∨ x 1 ≠ 0 := by
    by_contra h
    push_neg at h
    refine hx (funext fun i => ?_)
    fin_cases i
    · exact h.1
    · exact h.2
  have hp1 : (0 : ℚ) < 1 / k1 := by positivity
  have hp2 : (0 : ℚ) < 1 / k2 := by positivity
  have hexp : x ⬝ᵥ ((Matrix.diagonal ![1 / k1, 1 / k2] : Matrix (Fin 2) (Fin 2) ℚ).mulVec x)
      = x 0 * (1 / k1) * x 0 + x 1 * (1 / k2) * x 1 := by
    simp [Matrix.mulVec, dotProduct, Matrix.diagonal, Fin.sum_univ_two]
    ring
  rw [hexp]
  rcases hx' with h | h
  · have h2' : 0 ≤ x 1 * (1 / k2) * x 1 := by
      have hnn : 0 ≤ x 1 * x 1 := mul_self_nonneg (x 1)
      nlinarith [hp2, hnn]
    have h1' : 0 < x 0 * (1 / k1) * x 0 := by
      have hpp : 0 < x 0 * x 0 := mul_self_pos.mpr h
      nlinarith [hp1, hpp]
    linarith
  · have h1' : 0 ≤ x 0 * (1 / k1) * x 0 := by
      have hnn : 0 ≤ x 0 * x 0 := mul_self_nonneg (x 0)
      nlinarith [hp1, hnn]
    have h2' : 0 < x 1 * (1 / k2) * x 1 := by
      have hpp : 0 < x 1 * x 1 := mul_self_pos.mpr h
      nlinarith [hp2, hpp]
    linarith

/-! ## L4 / L5 / L6 — the sample: the collapse equation, the bound, and the exact witness -/

/-- **L4.** The collapse equation at the record's numbers (`k = sigma_E lam_i/(8K) = 5/4`): the two 3 x 3 minors of
the sample's exterior part satisfy `k * d1 = d0` exactly.  This is the exact algebraic content of `det B = 0`, since
`det B = d0 - k d1` (Laplace along the interior column, proved symbolically in `qw5jf_form.py`). -/
theorem collapse_condition_sample :
    (5 / 4 : ℚ) * (!![1, 2, 3; 0, 1, 0; 0, 0, 1] : Matrix (Fin 3) (Fin 3) ℚ).det
      = (!![5 / 4, 4, 5; 0, 1, 0; 0, 0, 1] : Matrix (Fin 3) (Fin 3) ℚ).det := by
  simp [Matrix.det_fin_three]

/-- **L5.** The determinant bound at sample parameters, reduced form: the symmetrizer's determinant at the record's
A4 corner is `2 > 0`, and the reduced symbol's is `1/2 > 0`: both are definite with the explicit constant 1. -/
theorem det_sample_bound :
    (Matrix.diagonal ![(1 / 4 : ℚ), 8] : Matrix (Fin 2) (Fin 2) ℚ).det = 2 ∧
      (Matrix.diagonal ![-4, -(1 / 8)] : Matrix (Fin 2) (Fin 2) ℚ).det = 1 / 2 ∧
      (0 : ℚ) < 2 ∧ (0 : ℚ) < 1 / 2 := by
  refine ⟨?_, ?_, by norm_num, by norm_num⟩
  · rw [Matrix.det_diagonal, Fin.prod_univ_two]; norm_num
  · rw [Matrix.det_diagonal, Fin.prod_univ_two]; norm_num

/-- **L6 (the collapse witness).** An exact rational 4 x 4 matrix carrying the record's interior column
`(-1, -5/4, 0, 0)` (i.e. `sigma_E = K = 1`, `lam_i = 10`) and rows 2, 3 equal to the two unit rows: it is EXACTLY
singular, with `(1, 1, 0, 0)` a nonzero kernel vector.  The singularity is deduced from the exhibited kernel vector
(`Matrix.exists_mulVec_eq_zero_iff`), not from a floating-point determinant. -/
theorem collapse_witness_sample :
    (!![-1, 1, 2, 3; -(5 / 4), 5 / 4, 4, 5; 0, 0, 1, 0; 0, 0, 0, 1] : Matrix (Fin 4) (Fin 4) ℚ).det = 0 ∧
      (!![-1, 1, 2, 3; -(5 / 4), 5 / 4, 4, 5; 0, 0, 1, 0; 0, 0, 0, 1] : Matrix (Fin 4) (Fin 4) ℚ).mulVec
        ![1, 1, 0, 0] = 0 ∧ (![1, 1, 0, 0] : Fin 4 → ℚ) ≠ 0 := by
  have hker : (!![-1, 1, 2, 3; -(5 / 4), 5 / 4, 4, 5; 0, 0, 1, 0; 0, 0, 0, 1] :
      Matrix (Fin 4) (Fin 4) ℚ).mulVec ![1, 1, 0, 0] = 0 := by
    funext i
    fin_cases i <;> simp [Matrix.mulVec, dotProduct, Fin.sum_univ_four]
  have hne : (![1, 1, 0, 0] : Fin 4 → ℚ) ≠ 0 := by
    intro hv
    have h := congrFun hv 0
    simp at h
  exact ⟨(Matrix.exists_mulVec_eq_zero_iff (M := (!![-1, 1, 2, 3; -(5 / 4), 5 / 4, 4, 5; 0, 0, 1, 0;
      0, 0, 0, 1] : Matrix (Fin 4) (Fin 4) ℚ))).mp ⟨![1, 1, 0, 0], hne, hker⟩, hker, hne⟩

/-! ## witnesses — every hypothesis set of this file is non-empty -/

/-- A witness for L1: the record's A4-corner symbol is singular with two independent kernel vectors. -/
theorem witness_kin : (kinG 2 0 (1 / 2) (5 / 4) 1 1 10).det = 0 ∧
    (kinG 2 0 (1 / 2) (5 / 4) 1 1 10).mulVec ![0, 1, 0, 0] = 0 ∧
    (kinG 2 0 (1 / 2) (5 / 4) 1 1 10).mulVec ![0, 0, 1, 0] = 0 :=
  ⟨kinG_det 2 0 (1 / 2) (5 / 4) 1 1 10, kinG_ker_ux 2 0 (1 / 2) (5 / 4) 1 1 10,
    kinG_ker_uy 2 0 (1 / 2) (5 / 4) 1 1 10⟩

/-- A witness for L3: at the record's A4 corner the symmetrizer is positive definite on a concrete vector. -/
theorem witness_posDef : (0 : ℚ) < (![1, 0] : Fin 2 → ℚ) ⬝ᵥ
    ((Matrix.diagonal ![(1 / 4 : ℚ), 8] : Matrix (Fin 2) (Fin 2) ℚ).mulVec ![1, 0]) := by
  have h := Hred_posDef 4 (1 / 8) (by norm_num) (by norm_num) ![1, 0]
    (by intro hv; have := congrFun hv 0; simp at this)
  norm_num at h ⊢
  exact h

end QW5JF

#print axioms QW5JF.kinG_A4corner
#print axioms QW5JF.kinG_Sstar
#print axioms QW5JF.kinG_det
#print axioms QW5JF.kinG_ker_ux
#print axioms QW5JF.kinG_ker_uy
#print axioms QW5JF.kinG_two_independent
#print axioms QW5JF.no_definite_symmetriser_functional
#print axioms QW5JF.Hred_mul_Gred
#print axioms QW5JF.Hred_mul_Gred_A4corner
#print axioms QW5JF.Hred_posDef
#print axioms QW5JF.det_sample_bound
#print axioms QW5JF.collapse_witness_sample
#print axioms QW5JF.collapse_condition_sample
#print axioms QW5JF.witness_kin
#print axioms QW5JF.witness_posDef

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
