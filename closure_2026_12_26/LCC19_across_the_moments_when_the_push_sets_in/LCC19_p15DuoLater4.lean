import LCC15_DuoLater4
import LCC19_Statement
import LCC19_Grow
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
/-! For the wider class of motions: what LCC15_DuoLater4 proves of a motion, changed in 3 places where the wider class asks for it. The slices of one story at the times near t are near that at t. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC15
open LCC1 LCC2 LCC3
open LCC13
namespace DuoL
open LCC15.DuoL hiding c_c1 c_k c_mu c_nu
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J)
lemma c_mu (M : Motion w K J A S) (ht : t ∈ J) : ContinuousAt (fun s => S.F.mu (pt s 0)) t := at0 (M.even.2.2 (pt t 0) ht).continuousAt
lemma c_nu (M : Motion w K J A S) (ht : t ∈ J) : ContinuousAt (fun s => S.F.nu (pt s 0)) t := at0 (M.even.1 (pt t 0) ht).continuousAt
lemma c_k (M : Motion w K J A S) (ht : t ∈ J) (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) : ContinuousAt (Lk S) t := at0 (f := S.grow) (grow_c1 M (e := pt t 0) ht oJ hA hK).continuousAt
lemma c_c1 (M : Motion w K J A S) (ht : t ∈ J) (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) : ContinuousAt (S.c1 w) t := by
  have he : (pt t 0) 0 ∈ J := ht
  have a : ContinuousAt (fun e => -2 * D 0 S.grow e - 24 * Real.pi * w.c.G * S.kp e * S.F.mu e) (pt t 0) :=
    (continuousAt_const.mul (D_ca (grow_c1 M he oJ hA hK) 0)).sub ((continuousAt_const.mul (kp_c1 M he).continuousAt).mul (M.even.2.2 _ he).continuousAt)
  have b := at0 a
  simp only [pt_zero] at b
  exact b
include oJ hA hK M F
include ht
end eqs
end DuoL
end LCC19
