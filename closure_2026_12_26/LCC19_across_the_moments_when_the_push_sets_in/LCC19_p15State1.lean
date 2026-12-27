import LCC15_State1
import LCC19_Statement
import LCC19_p13Motion
import LCC19_p13Seen
import LCC19_p13Slip
import LCC19_p15Flat1
import LCC19_p15Rate1
import LCC19_p15Relabel2
/-! For the wider class of motions: what LCC15_State1 proves of a motion, word for word. The state of a slice of a world made of flat sheets, told by its moving data: tools, the clocks' mean pace, and what is near what. -/
open MeasureTheory Set Filter Topology
namespace LCC19
open LCC15
open LCC1 LCC2 LCC3
open LCC13
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up sD)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}
namespace State
open LCC15.State hiding mom_carry
/-- the momentum of LCC13 is that of the statement -/
lemma mom_carry (M : Motion w K J A S) (j : Fin k) {e : Event} (he : e 0 ∈ J) : S.mom j e = carry S j e := by
  have n : 0 < S.N (spot (S.F.v j) e) := M.N.2 _ he
  have s := Real.sqrt_pos.2 (slow_is M he j)
  funext i
  show (∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l) / S.own j e = (∑ l, S.h (spot (S.F.v j) e) i l * S.speed j e l) / √(1 - bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e))
  rw [own_is M he j, show (∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l) = S.N (spot (S.F.v j) e) * ∑ l, S.h (spot (S.F.v j) e) i l * S.speed j e l by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by rw [dash_speed n.ne']; ring]
  field_simp
end State
open LCC15.State hiding mom_carry
open LCC19.State
end LCC19
