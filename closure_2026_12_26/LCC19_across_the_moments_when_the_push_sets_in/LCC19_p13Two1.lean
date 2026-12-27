import LCC13_Two1
import LCC19_Statement
import LCC19_p13Eqs3
/-! For the wider class of motions: what LCC13_Two1 proves of a motion, word for word. Two motions in one state: how the change of the shape differs, and how the action's first change differs along any change of the shape. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump first
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}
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
end LCC19
