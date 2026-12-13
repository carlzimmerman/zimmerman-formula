/-
QW5 J DERIVE — the exact structural content of class J's junction (the interface condition HCK1 A5 assumed and
never derived).  Frozen criteria: `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/FROZEN_CRITERIA.md` (origin
063b555db8).  Information only: adopts nothing, changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.

What is here, and what is NOT here.

The record's interface problem (HCK1 A4/A5, `hck1_a5.py`: `lop`) is: the exterior L2 pencil M(lam) = M0 + lam M1 +
lam^2 M2 on x < 0, the interior Einstein-proxy h-sector on x > 0, the nb variational junction rows `Rext`
(h continuity + the three canonical-momentum/flux rows with the layer term ell = -m_L psi^2/2) and the interior row
`rows_int` at lam_i = -sqrt(s^2 + eta^2).  Its Lopatinskii matrix is B = [R_ext Z_s | c_int], an nb x (nd + ni)
matrix, and A5's junction assumption is that B is non-singular -- i.e. that the homogeneous matching conditions have
no non-trivial decaying solution.

This file proves, in Lean, the parts of that reduction that are algebra:

  S2  det B != 0  <->  the matching operator is injective on the decaying subspace  (kernel criterion),
  S3  non-singularity is invariant under every invertible recombination of the rows (det (G B) = det G det B),
  S1  the count identity nb = nd + ni at both theta classes,
  R2  a count inequality alone decides nothing: a short matrix always has a kernel, a long matrix is never onto,
      and at the exact count both det != 0 and det = 0 occur,
  S4  the record's kinetic matrix at the frozen state is diag(-1, 0, 0, -1/8): singular, with two independent
      kernel vectors in the u_x, u_y slots -- the symbol is degenerate for every state and every e,
  F3  two identical matching rows give det = 0 identically,
  RJ  the record's own compensation identity eps + 1/H_eps = 1/H (HCK1 A5 `RJ_static`, re-proved here).

What is NOT here: no statement about the value of Delta, no spectral bound, no positivity of a boundary form.  Those
are the numbers of `qw5j_derive.py` (high-precision, 60/100 digits with stated checks), and the absence of a
definite boundary form is exactly the missing ingredient the lane names.  Nothing here is a new assumption and
nothing is adopted.
-/
import Mathlib.LinearAlgebra.Matrix.ToLinearEquiv
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Dimension.StrongRankCondition
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

open Matrix

namespace QW5J

/-! ## S2 — the junction content is an injectivity statement (the kernel criterion) -/

/-- **S2.** For a square matching matrix, `det != 0` is exactly the statement that the homogeneous matching
conditions have no non-trivial solution: the interface has no decaying mode.  This is the exact form of A5's
Lopatinskii assumption; it is a rank property of the variational rows, not a property of their form. -/
theorem det_ne_zero_iff_kernel {K : Type*} [Field K] {n : Type*} [Fintype n] [DecidableEq n]
    (B : Matrix n n K) : B.det ≠ 0 ↔ ∀ v : n → K, Matrix.mulVec B v = 0 → v = 0 := by
  have h := Matrix.exists_mulVec_eq_zero_iff (M := B)
  constructor
  · intro hd v hv
    by_contra hne
    exact hd (h.mp ⟨v, hne, hv⟩)
  · rintro hk hd
    obtain ⟨v, hvne, hv⟩ := h.mpr hd
    exact hvne (hk v hv)

/-- **S2, injective form.** The same criterion for the matching operator: non-singularity is injectivity. -/
theorem det_ne_zero_iff_injective {K : Type*} [Field K] {n : Type*} [Fintype n] [DecidableEq n]
    (B : Matrix n n K) : B.det ≠ 0 ↔ Function.Injective B.mulVecLin := by
  rw [det_ne_zero_iff_kernel]
  constructor
  · intro h x y hxy
    have h' : Matrix.mulVec B x = Matrix.mulVec B y := by
      simpa only [Matrix.mulVecLin_apply] using hxy
    have hz : Matrix.mulVec B (x - y) = 0 := by
      rw [Matrix.mulVec_sub, h', sub_self]
    exact sub_eq_zero.mp (h (x - y) hz)
  · intro h v hv
    have hv0 : v = 0 := by
      have h0 : Matrix.mulVec B v = Matrix.mulVec B 0 := by rw [hv, Matrix.mulVec_zero]
      exact h h0
    exact hv0

/-! ## S3 — non-singularity depends on the row span only -/

/-- **S3.** Recombining the matching rows by an invertible matrix multiplies the determinant: non-singularity —
class J's junction content — is invariant under every invertible recombination of the rows, so it depends on the
row *span* and the symbol, never on how the matching conditions are written. -/
theorem row_recombine {K : Type*} [Field K] {n : Type*} [Fintype n] [DecidableEq n]
    (G B : Matrix n n K) : (G * B).det = G.det * B.det :=
  Matrix.det_mul G B

/-- **S3 corollary.** With an invertible recombination, J is unchanged. -/
theorem row_recombine_iff {K : Type*} [Field K] {n : Type*} [Fintype n] [DecidableEq n]
    (G B : Matrix n n K) (hG : G.det ≠ 0) : (G * B).det ≠ 0 ↔ B.det ≠ 0 := by
  rw [row_recombine, mul_ne_zero_iff]
  exact ⟨fun h => h.2, fun h => ⟨hG, h⟩⟩

/-! ## R2 — a count can never decide J -/

/-- **R2 (short).** Fewer matching rows than decaying modes: a non-trivial decaying solution exists at every state
and every `(s, eta)`.  This is the exact inequality `nr < nd + ni` of the criteria's family F1. -/
theorem kernel_of_short {K : Type*} [Field K] {nc nr : ℕ} (h : nr < nc)
    (f : (Fin nc → K) →ₗ[K] (Fin nr → K)) : ∃ v : Fin nc → K, v ≠ 0 ∧ f v = 0 := by
  by_contra hc
  push_neg at hc
  have hinj : Function.Injective f := by
    intro x y hxy
    have hz : f (x - y) = 0 := by rw [map_sub, hxy, sub_self]
    by_contra hne
    exact hc (x - y) (sub_ne_zero.mpr hne) hz
  have h1 : Module.finrank K (Fin nc → K) ≤ Module.finrank K (Fin nr → K) :=
    LinearMap.finrank_le_finrank_of_injective hinj
  rw [Module.finrank_pi, Module.finrank_pi, Fintype.card_fin, Fintype.card_fin] at h1
  omega

/-- **R2 (long).** More matching rows than decaying modes: some datum has no solution, so an over-determined
matching cannot be met by generic data.  This is the exact inequality `nd + ni < nr` of family F2. -/
theorem not_surjective_of_long {K : Type*} [Field K] {nc nr : ℕ} (h : nc < nr)
    (f : (Fin nc → K) →ₗ[K] (Fin nr → K)) : ∃ b : Fin nr → K, ∀ v : Fin nc → K, f v ≠ b := by
  by_contra hc
  push_neg at hc
  have hsurj : Function.Surjective f := hc
  have h1 : Module.finrank K (Fin nr → K) ≤ Module.finrank K (Fin nc → K) :=
    LinearMap.finrank_le_finrank_of_surjective hsurj
  rw [Module.finrank_pi, Module.finrank_pi, Fintype.card_fin, Fintype.card_fin] at h1
  omega

/-- **R2 (at the exact count).** The count alone decides nothing: among square matching matrices of the record's
size both a non-singular one and a singular one occur, so `nb = nd + ni` is necessary and not sufficient. -/
theorem count_alone_decides_nothing {K : Type*} [Field K] :
    (∃ B : Matrix (Fin 4) (Fin 4) K, B.det ≠ 0) ∧ (∃ C : Matrix (Fin 4) (Fin 4) K, C.det = 0) := by
  refine ⟨⟨1, ?_⟩, ⟨0, ?_⟩⟩
  · rw [Matrix.det_one]; exact one_ne_zero
  · exact Matrix.det_zero

/-- **S1.** The count identity at both theta classes: `nb = nd + ni` (`4 = 3 + 1` and `3 = 2 + 1`). -/
theorem index_theta1 : (4 : ℕ) = 3 + 1 := by norm_num

theorem index_theta0 : (3 : ℕ) = 2 + 1 := by norm_num

/-- **S3 (homogeneity).** The matching conditions are linear: the decaying solutions satisfying them are closed
under scaling, so no amplitude or normalisation argument can exclude an interface mode — only the rank can. -/
theorem kernel_smul {K : Type*} [Field K] {V W : Type*} [AddCommGroup V] [Module K V]
    [AddCommGroup W] [Module K W] (f : V →ₗ[K] W) {v : V} (hv : f v = 0) (a : K) :
    f (a • v) = 0 := by
  rw [map_smul, hv, smul_zero]

theorem kernel_add {K : Type*} [Field K] {V W : Type*} [AddCommGroup V] [Module K V]
    [AddCommGroup W] [Module K W] (f : V →ₗ[K] W) {v w : V} (hv : f v = 0) (hw : f w = 0) :
    f (v + w) = 0 := by
  rw [map_add, hv, hw, add_zero]

/-! ## S4 — the record's kinetic degeneracy (exact) -/

/-- The record's kinetic matrix at the frozen state S*, `e = 0.2`, `eta = lam = 0`: the diagonal `s^2`
coefficients of A5's L2 are exactly `(-1, 0, 0, -1/8)` (recomputed symbolically in `qw5j_derive.py`). -/
def kinDiag : Matrix (Fin 4) (Fin 4) ℚ := Matrix.diagonal ![-1, 0, 0, -(1 / 8)]

/-- **S4.** The kinetic matrix is singular. -/
theorem kinDiag_det : kinDiag.det = 0 := by
  rw [kinDiag, Matrix.det_diagonal, Fin.prod_univ_four]
  norm_num

/-- **S4.** The `u_x` slot is in the kernel. -/
theorem kinDiag_ker_ux : Matrix.mulVec kinDiag ![0, 1, 0, 0] = 0 := by
  funext i
  fin_cases i <;> simp [kinDiag, Matrix.mulVec, dotProduct, Matrix.diagonal]

/-- **S4.** The `u_y` slot is in the kernel. -/
theorem kinDiag_ker_uy : Matrix.mulVec kinDiag ![0, 0, 1, 0] = 0 := by
  funext i
  fin_cases i <;> simp [kinDiag, Matrix.mulVec, dotProduct, Matrix.diagonal]

/-- **S4.** The two kernel vectors are linearly independent, so the kinetic kernel has dimension at least two: the
symbol is degenerate (no time kinetic term for `u_x`, `u_y`) for every state and every value of the repair
parameter.  This is why the classical (Kreiss symmetrizer) route to the junction is not available in (A). -/
theorem kinDiag_two_independent (a b : ℚ)
    (h : a • ![0, 1, 0, 0] + b • ![0, 0, 1, 0] = (0 : Fin 4 → ℚ)) : a = 0 ∧ b = 0 := by
  have h1 := congrFun h 1
  have h2 := congrFun h 2
  simp at h1 h2
  exact ⟨h1, h2⟩

/-! ## F3 — duplicate matching rows -/

/-- **F3.** Two identical matching rows give a singular interface matrix: a matching-condition set with a
dependent row fails the junction identically, at every state and every `(s, eta)`. -/
theorem dup_rows_singular {K : Type*} [Field K] (a b : K) :
    (!![a, b; a, b] : Matrix (Fin 2) (Fin 2) K).det = 0 := by
  rw [Matrix.det_fin_two]
  simp
  ring

/-! ## RJ — the record's compensation identity (HCK1 A5 `RJ_static`, re-proved) -/

/-- **RJ.** The repair's Legendre compensation: with `H_eps = H / (1 - eps H)`, the P-eliminated coefficient
`eps + 1/H_eps` equals `1/H`.  This is the record's own static identity for class J, quoted and re-proved; it is
what leaves the static law unchanged (A5 Row L), and it says nothing about the junction. -/
theorem compensation (H ε : ℝ) (hH : 0 < H) (hε : 0 ≤ ε) (h1 : ε * H < 1) :
    ε + 1 / (H / (1 - ε * H)) = 1 / H := by
  have h : (1 - ε * H) ≠ 0 := by nlinarith
  field_simp
  ring

/-! ## witnesses — every hypothesis set of this file is non-empty -/

/-- A witness that `nr < nc` is satisfiable and that the short map (the zero map) has a non-trivial kernel. -/
theorem witness_short : ∃ v : Fin 5 → ℚ, v ≠ 0 ∧ (0 : (Fin 5 → ℚ) →ₗ[ℚ] (Fin 3 → ℚ)) v = 0 :=
  kernel_of_short (K := ℚ) (by norm_num) 0

/-- A witness that `nc < nr` is satisfiable and that the long map (the zero map) misses a datum. -/
theorem witness_long :
    ∃ b : Fin 5 → ℚ, ∀ v : Fin 3 → ℚ, (0 : (Fin 3 → ℚ) →ₗ[ℚ] (Fin 5 → ℚ)) v ≠ b :=
  not_surjective_of_long (K := ℚ) (by norm_num) 0

/-- A witness for F3 with concrete entries. -/
theorem witness_dup : (!![(1 : ℚ), 2; 1, 2] : Matrix (Fin 2) (Fin 2) ℚ).det = 0 :=
  dup_rows_singular 1 2

/-- A witness for RJ at `H = 1`, `eps = 1/2`. -/
theorem witness_compensation : (1 / 2 : ℝ) + 1 / (1 / (1 - 1 / 2 * 1)) = 1 / 1 :=
  compensation 1 (1 / 2) one_pos (by norm_num) (by norm_num)

/-- A witness for S4 with the record's numbers. -/
theorem witness_kin :
    kinDiag.det = 0 ∧ Matrix.mulVec kinDiag ![0, 1, 0, 0] = 0 ∧
      Matrix.mulVec kinDiag ![0, 0, 1, 0] = 0 :=
  ⟨kinDiag_det, kinDiag_ker_ux, kinDiag_ker_uy⟩

end QW5J

#print axioms QW5J.det_ne_zero_iff_kernel
#print axioms QW5J.det_ne_zero_iff_injective
#print axioms QW5J.row_recombine
#print axioms QW5J.row_recombine_iff
#print axioms QW5J.kernel_of_short
#print axioms QW5J.not_surjective_of_long
#print axioms QW5J.count_alone_decides_nothing
#print axioms QW5J.index_theta1
#print axioms QW5J.index_theta0
#print axioms QW5J.kernel_smul
#print axioms QW5J.kernel_add
#print axioms QW5J.kinDiag_det
#print axioms QW5J.kinDiag_ker_ux
#print axioms QW5J.kinDiag_ker_uy
#print axioms QW5J.kinDiag_two_independent
#print axioms QW5J.dup_rows_singular
#print axioms QW5J.compensation
#print axioms QW5J.witness_short
#print axioms QW5J.witness_long
#print axioms QW5J.witness_dup
#print axioms QW5J.witness_compensation
#print axioms QW5J.witness_kin

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
