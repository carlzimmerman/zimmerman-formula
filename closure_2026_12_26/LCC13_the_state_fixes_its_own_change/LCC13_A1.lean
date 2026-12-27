import LCC13_Eqs3
/-! Tools for the slice: what may be summed, forms of three numbers. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

/-! ### forms of three numbers -/
/-- h_ij u^i v^j -/
noncomputable def bil (h : Shape) (u v : Fin 3 → ℝ) : ℝ := ∑ i, ∑ j, h i j * u i * v j
section bil
variable {h : Shape}
lemma sq_bil (h : Shape) (P : Space) : sq h P = bil h P P := rfl
lemma bil_comm (s : ∀ i j, h i j = h j i) (u v : Fin 3 → ℝ) : bil h u v = bil h v u := by
  unfold bil; rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by rw [s j i]; ring
lemma bil_low (h : Shape) (u v : Fin 3 → ℝ) : bil h u v = ∑ i, v i * ∑ l, h l i * u l := by
  unfold bil; rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
lemma bil_pos (H : Real3 h) {u : Fin 3 → ℝ} (hu : u ≠ 0) : 0 < bil h u u := by
  have k := H.dotProduct_mulVec_pos hu
  refine k.trans_eq ?_
  simp only [bil, dotProduct, Matrix.mulVec, Matrix.of_apply, Finset.mul_sum, star_trivial]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
lemma bil_nonneg (H : Real3 h) (u : Fin 3 → ℝ) : 0 ≤ bil h u u := by
  by_cases z : u = 0
  · rw [z]; simp [bil]
  · exact (bil_pos H z).le
lemma bil_zero (H : Real3 h) {u : Fin 3 → ℝ} (z : bil h u u = 0) : u = 0 := by
  by_contra q; exact (bil_pos H q).ne' z
lemma bil_exp (s : ∀ i j, h i j = h j i) (u v : Fin 3 → ℝ) (x : ℝ) : bil h (fun i => x * u i + v i) (fun i => x * u i + v i) = bil h u u * (x * x) + 2 * bil h u v * x + bil h v v := by
  have e := bil_comm s u v
  have k : bil h (fun i => x * u i + v i) (fun i => x * u i + v i) = bil h u u * (x * x) + bil h u v * x + bil h v u * x + bil h v v := by
    simp only [bil, Fin.sum_univ_three]; ring
  rw [k, ← e]; ring
lemma bil_cs (H : Real3 h) (u v : Fin 3 → ℝ) : bil h u v ^ 2 ≤ bil h u u * bil h v v := by
  have := discrim_le_zero fun x : ℝ => (bil_nonneg H _).trans_eq (bil_exp (real_symm H) u v x)
  unfold discrim at this; nlinarith
lemma bil_sub (s : ∀ i j, h i j = h j i) (u v : Fin 3 → ℝ) : bil h (fun i => u i - v i) (fun i => u i - v i) = bil h u u - 2 * bil h u v + bil h v v := by
  have a := bil_comm s u v
  have k : bil h (fun i => u i - v i) (fun i => u i - v i) = bil h u u - bil h u v - bil h v u + bil h v v := by simp only [bil, Fin.sum_univ_three]; ring
  rw [k, ← a]; ring
lemma real_qi (H : Real3 h) : Real3 (qi h) := by have := H.inv; exact this
/-- lowered with h, raised with its inverse: the same -/
lemma low_up (H : Real3 h) (d : Fin 3 → ℝ) (i : Fin 3) : ∑ l, h i l * ∑ m, qi h l m * d m = d i := by
  have k : ((Matrix.of h) * (Matrix.of (qi h))).mulVec d = d := by rw [show Matrix.of h * Matrix.of (qi h) = 1 from qi_inv (real_det H), Matrix.one_mulVec]
  rw [← Matrix.mulVec_mulVec] at k
  exact congrFun k i
/-- how a vector meets slopes -/
lemma meet_cs (H : Real3 h) (P d : Fin 3 → ℝ) : (∑ i, P i * d i) ^ 2 ≤ bil h P P * bil (qi h) d d := by
  have s := real_symm H
  have qs := qi_symm s
  set u : Fin 3 → ℝ := fun l => ∑ m, qi h l m * d m with hu
  have a : bil h P u = ∑ i, P i * d i := by
    rw [bil_comm s, bil_low]; exact Finset.sum_congr rfl fun i _ => by rw [← low_up H d i]; simp only [s _ i, hu]
  have b : bil h u u = bil (qi h) d d := by
    rw [bil_low, bil_low]; refine Finset.sum_congr rfl fun i _ => ?_
    have : ∑ l, h l i * u l = d i := by rw [← low_up H d i]; simp only [s _ i, hu]
    rw [this, hu, mul_comm]; simp only [qs i]
  rw [← a, ← b]; exact bil_cs H P u
/-- the trace of a square, q E q E, is never below zero -/
lemma two_nonneg {q : Shape} (H : Real3 q) {E : Shape} (s : ∀ i j, E i j = E j i) : 0 ≤ ∑ i, ∑ j, up q E i j * up q E j i := by
  obtain ⟨B, hB⟩ : ∃ B : Matrix (Fin 3) (Fin 3) ℝ, Matrix.of q = B.conjTranspose * B := by
    open scoped MatrixOrder in
    exact CStarAlgebra.nonneg_iff_eq_star_mul_self.mp H.posSemidef.nonneg
  have Es : (Matrix.of E).transpose = Matrix.of E := by ext i j; exact s j i
  have hB' : Matrix.of q = B.transpose * B := by rw [hB]; rfl
  have U : Matrix.of (up q E) = Matrix.of q * Matrix.of E := by ext i j; rfl
  have a : ∑ i, ∑ j, up q E i j * up q E j i = (Matrix.of (up q E) * Matrix.of (up q E)).trace := rfl
  set T := B * Matrix.of E * B.transpose with hT
  have Ts : T.transpose = T := by rw [hT, Matrix.transpose_mul, Matrix.transpose_mul, Matrix.transpose_transpose, Es, Matrix.mul_assoc]
  have b : (Matrix.of (up q E) * Matrix.of (up q E)).trace = (T * T).trace := by
    rw [U, hB', hT, show B.transpose * B * Matrix.of E * (B.transpose * B * Matrix.of E) = B.transpose * (B * Matrix.of E * B.transpose * B * Matrix.of E) by simp only [Matrix.mul_assoc], Matrix.trace_mul_comm]
    simp only [Matrix.mul_assoc]
  rw [a, b]
  refine Finset.sum_nonneg fun i _ => ?_
  show 0 ≤ ∑ j, T i j * T j i
  exact Finset.sum_nonneg fun j _ => by rw [show T j i = T i j from congrFun (congrFun Ts i) j]; exact mul_self_nonneg _
/-- k^i_j k^j_i is at least a third of the trace squared -/
lemma third (H : Real3 h) {E : Shape} (s : ∀ i j, E i j = E j i) : (∑ i, up (qi h) E i i) ^ 2 / 3 ≤ ∑ i, ∑ j, up (qi h) E i j * up (qi h) E j i := by
  set θ := ∑ i, up (qi h) E i i with hθ
  have k := two_nonneg (real_qi H) (E := fun i j => E i j - θ / 3 * h i j) fun i j => by rw [s i j, real_symm H i j]
  have o : ∀ i j, ∑ l, qi h i l * h l j = if i = j then 1 else 0 := fun i j => by
    have m := Matrix.nonsing_inv_mul (Matrix.of h) (isUnit_iff_ne_zero.2 (real_det H).ne')
    have := congrFun (congrFun m i) j
    rw [Matrix.one_apply] at this; exact this
  have e : ∀ i j, up (qi h) (fun i j => E i j - θ / 3 * h i j) i j = up (qi h) E i j - θ / 3 * if i = j then 1 else 0 := fun i j => by
    rw [← o i j]; unfold up; rw [Finset.mul_sum, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun l _ => by ring
  simp only [e] at k
  generalize up (qi h) E = U at *
  simp only [Fin.sum_univ_three] at *
  simp at k
  have z : θ * θ = θ * (U 0 0 + U 1 1 + U 2 2) := by rw [← hθ]
  nlinarith
end bil
end LCC13
