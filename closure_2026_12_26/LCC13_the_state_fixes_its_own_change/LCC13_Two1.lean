import LCC13_Eqs3
/-! Two motions in one state: how the change of the shape differs, and how the action's first change differs along any change of the shape. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- the part that reads how fast the shape changes, along a line of shapes -/
theorem Kin_turn {h s0 X : Shape} (hd : 0 < (Matrix.of h).det) {N : ℝ} (hN : N ≠ 0) (ς : ℝ) :
    HasDerivAt (fun r : ℝ => Kin N (h + r • X) s0 ς)
      (√(Matrix.of h).det / N * (1 / 2 * (∑ i, ∑ j, qi h i j * X j i) * (∑ i, ∑ j, up (qi h) (fun i j => s0 i j / 2) i j * up (qi h) (fun i j => s0 i j / 2) j i - (∑ i, up (qi h) (fun i j => s0 i j / 2) i i) ^ 2)
          - 2 * (∑ i, ∑ j, ∑ a, ∑ b, qi h i a * X a b * up (qi h) (fun i j => s0 i j / 2) b j * up (qi h) (fun i j => s0 i j / 2) j i)
          + 2 * (∑ i, up (qi h) (fun i j => s0 i j / 2) i i) * (∑ i, ∑ a, ∑ b, qi h i a * X a b * up (qi h) (fun i j => s0 i j / 2) b i))
        + (-(4 * (∑ i, ∑ a, ∑ b, qi h i a * X a b * up (qi h) (fun i j => s0 i j / 2) b i) * ς) + 3 * (∑ i, ∑ j, qi h i j * X j i) * ς ^ 2 / √(Matrix.of h).det) / N) 0 := by
  have R := (Real.sqrt_pos.2 hd).ne'
  have hH : ∀ i j, HasDerivAt (fun r : ℝ => (h + r • X) i j) (X i j) 0 := fun i j => by simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const (X i j)).const_add (h i j)
  have h0 : h + (0 : ℝ) • X = h := by simp
  have rt := root_turn (H := fun r : ℝ => h + r • X) hH h0 hd
  have U : ∀ i j, HasDerivAt (fun r : ℝ => up (qi (h + r • X)) (fun i j => s0 i j / 2) i j) (-∑ a, ∑ b, qi h i a * X a b * up (qi h) (fun i j => s0 i j / 2) b j) 0 := fun i j => by
    have := HasDerivAt.fun_sum (u := Finset.univ) fun l (_ : l ∈ Finset.univ) => (qi_turn (H := fun r : ℝ => h + r • X) hH h0 hd i l).mul_const (s0 l j / 2)
    refine this.congr_deriv ?_
    unfold up; simp only [Fin.sum_univ_three]; ring
  have T := HasDerivAt.fun_sum (u := Finset.univ) fun i (_ : i ∈ Finset.univ) => U i i
  have E := HasDerivAt.fun_sum (u := Finset.univ) fun i (_ : i ∈ Finset.univ) => HasDerivAt.fun_sum (u := Finset.univ) fun j (_ : j ∈ Finset.univ) => (U i j).fun_mul (U j i)
  have p1 := (rt.div_const N).fun_mul (E.fun_sub (T.fun_pow 2))
  have p2 := (((T.const_mul 4).mul_const ς).fun_sub ((hasDerivAt_const (0 : ℝ) (6 * ς ^ 2)).fun_div rt (by rw [h0]; exact R))).div_const N
  unfold Kin
  refine (p1.fun_add p2).congr_deriv ?_
  simp only [h0]
  generalize √(Matrix.of h).det = R0 at *
  generalize up (qi h) (fun i j => s0 i j / 2) = u
  generalize qi h = q
  simp only [Fin.sum_univ_three]; field_simp; ring

section one
variable (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
/-- the same, in the names of the slice: only the helper's spreading and what the state holds is read -/
theorem Kin_named (X : Shape) : HasDerivAt (fun r : ℝ => Kin (S.N e) (S.h e + r • X) (sD S.h e 0) (LCC9.spread S.l e))
    (S.root e * (S.N e * (1 / 2 * (∑ i, up (S.q e) X i i) * (S.kk e - S.grow e ^ 2) - 2 * (∑ i, ∑ j, ∑ a, up (S.q e) X i a * S.mb e a j * S.mb e j i) + 2 * S.grow e * (∑ i, ∑ a, up (S.q e) X i a * S.mb e a i))
      - 2 * S.sig e * ∑ i, ∑ a, up (S.q e) X i a * S.mb e a i)) 0 := by
  have n := (M.N.2 e he).ne'; have r := (root0 M he).ne'
  refine (Kin_turn (M.det he) n (LCC9.spread S.l e)).congr_deriv ?_
  rw [sig_root M he]
  have hU : up (qi (S.h e)) (fun i j => sD S.h e 0 i j / 2) = S.U e := rfl
  have m : ∀ i j, S.U e i j = S.N e * S.mb e i j + S.sig e * if i = j then 1 else 0 := fun i j => by rw [mb_eq M he]; field_simp; ring
  have x1 : ∑ i, ∑ j, qi (S.h e) i j * X j i = ∑ i, up (S.q e) X i i := rfl
  have x2 : ∀ i b, ∑ a, qi (S.h e) i a * X a b = up (S.q e) X i b := fun i b => rfl
  have x3 : ∑ i, ∑ j, ∑ a, ∑ b, qi (S.h e) i a * X a b * S.U e b j * S.U e j i = ∑ i, ∑ j, ∑ b, up (S.q e) X i b * S.U e b j * S.U e j i := by
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun b _ => ?_; rw [← x2]; simp only [Finset.sum_mul]
  have x4 : ∑ i, ∑ a, ∑ b, qi (S.h e) i a * X a b * S.U e b i = ∑ i, ∑ b, up (S.q e) X i b * S.U e b i := by
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun b _ => ?_; rw [← x2]; simp only [Finset.sum_mul]
  rw [hU, x1, x3, x4]
  have hr : √(Matrix.of (S.h e)).det = S.root e := rfl
  rw [hr, grow_sum]; unfold Story.kk
  simp only [m]
  generalize up (S.q e) X = V; generalize S.mb e = b at *
  generalize S.root e = R0 at *; generalize S.N e = N0 at *; generalize S.sig e = σ at *
  simp only [Fin.sum_univ_three]
  simp only [show (0 : Fin 3) = 1 ↔ False by decide, show (0 : Fin 3) = 2 ↔ False by decide, show (1 : Fin 3) = 0 ↔ False by decide, show (1 : Fin 3) = 2 ↔ False by decide, show (2 : Fin 3) = 0 ↔ False by decide, show (2 : Fin 3) = 1 ↔ False by decide, ite_true, ite_false, mul_one, mul_zero, add_zero]
  field_simp; ring
end one
end LCC13
