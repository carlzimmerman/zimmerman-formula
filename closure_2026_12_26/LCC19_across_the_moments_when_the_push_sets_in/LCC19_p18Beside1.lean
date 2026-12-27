import LCC18_Beside1
import LCC19_Statement
import LCC19_p13A2
import LCC19_p13A5
import LCC19_p13Motion
import LCC19_p13Seen
import LCC19_p13Slip
import LCC19_p13Two6
import LCC19_p15Coer2
import LCC19_p15Flat1
import LCC19_p15Rate1
import LCC19_p15State1
import LCC19_p18Coer
import LCC19_p18FamOf
import LCC19_p18State
/-! For the wider class of motions: what LCC18_Beside1 proves of a motion, changed in 1 place where the wider class asks for it. Near a given slice the same matter, the same box and the same wave: tools. Helpers in the namespace LCC18.Beside. -/
open MeasureTheory Set Filter Topology
namespace LCC19
open LCC18
open LCC15 hiding Mov flat_mu flat_nu slc
open LCC1 LCC2 LCC3
open LCC13
namespace Beside
open LCC18.Beside hiding even_same
section slice
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}
/-- the even numbers are told by the moving data -/
lemma even_same (hA : 0 < A) (hK : Stuff K A) (oJ : IsOpen J) (ht : t ∈ J) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Sheets K J S) (F' : Sheets K J S') (m : Mov K A t S S') :
    S'.F.mu (pt t 0) = S.F.mu (pt t 0) ∧ S'.F.nu (pt t 0) = S.F.nu (pt t 0) := by
  have p := (vol_pos hA (slc oJ hA hK M F ht)).ne'
  have a := flat_mu oJ hA hK M F ht; have a' := flat_mu oJ hA hK M' F' ht
  have b := flat_nu oJ hA hK M F ht; have b' := flat_nu oJ hA hK M' F' ht
  rw [m.V] at a' b'
  exact ⟨mul_right_cancel₀ p (a'.trans a.symm), mul_right_cancel₀ p (b'.trans b.symm)⟩
end slice
end Beside
end LCC19
