import LCC13_Two6
import LCC19_Statement
import LCC19_p13Two5
/-! For the wider class of motions: what LCC13_Two6 proves of a motion, word for word. Two motions in one state: the change of matter's energy. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb emb_zero emb_succ)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}
/-- energy and momentum of a bit: gamma^2 = 1 + h^ij p_i p_j -/
lemma gam_mom (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (j : Fin k) : S.gam j e ^ 2 = 1 + ∑ i, ∑ l, S.q (spot (S.F.v j) e) i l * S.mom j e i * S.mom j e l := by
  have he' : (spot (S.F.v j) e) 0 ∈ J := he
  have o := own_pos M he j
  have o2 : S.own j e ^ 2 = S.N (spot (S.F.v j) e) ^ 2 - sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) := Real.sq_sqrt (Real.sqrt_pos.1 o).le
  have k1 : ∀ i m, ∑ l, S.q (spot (S.F.v j) e) i l * S.h (spot (S.F.v j) e) l m = if i = m then 1 else 0 := fun i m => qh M he' i m
  have k2 : ∀ i, ∑ l, S.q (spot (S.F.v j) e) i l * (∑ m, S.h (spot (S.F.v j) e) l m * dash (S.F.v j) e m) = dash (S.F.v j) e i := fun i => by
    have : ∑ l, S.q (spot (S.F.v j) e) i l * (∑ m, S.h (spot (S.F.v j) e) l m * dash (S.F.v j) e m) = ∑ m, (∑ l, S.q (spot (S.F.v j) e) i l * S.h (spot (S.F.v j) e) l m) * dash (S.F.v j) e m := by
      simp only [Finset.mul_sum, Finset.sum_mul]; rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    rw [this]; simp only [k1]; simp
  have k3 : ∑ i, ∑ l, S.q (spot (S.F.v j) e) i l * S.mom j e i * S.mom j e l = sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) / S.own j e ^ 2 := by
    calc ∑ i, ∑ l, S.q (spot (S.F.v j) e) i l * S.mom j e i * S.mom j e l
        = ∑ i, S.mom j e i * (∑ l, S.q (spot (S.F.v j) e) i l * (∑ m, S.h (spot (S.F.v j) e) l m * dash (S.F.v j) e m)) / S.own j e := by
          refine Finset.sum_congr rfl fun i _ => ?_
          rw [Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun l _ => by unfold Story.mom; ring
      _ = _ := by
          simp only [k2]; unfold Story.mom sq
          simp only [Fin.sum_univ_three]; field_simp
  rw [k3]; unfold Story.gam
  have : S.N (spot (S.F.v j) e) ^ 2 = S.own j e ^ 2 + sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) := by linarith
  rw [div_pow, this]; field_simp
end LCC19
