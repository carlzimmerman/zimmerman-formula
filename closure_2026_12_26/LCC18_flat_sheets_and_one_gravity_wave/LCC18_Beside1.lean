import LCC18_FamOf
import LCC18_State
import LCC18_Coer
import LCC18_Tell
import LCC15_Beside
/-! Near a given slice the same matter, the same box and the same wave: tools. Helpers in the namespace LCC18.Beside. -/
open MeasureTheory Set Filter Topology
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
namespace Beside
/-- a world of flat sheets is one on every shorter stretch of times -/
lemma flat_mono {k : ℕ} {K : Fin k → Kind} {I J : Set ℝ} {S : Story k} (h : I ⊆ J) (F : Sheets K J S) : Sheets K I S where
  stuff := F.stuff
  clock e he := F.clock e (h he)
  shape e he := F.shape e (h he)
  straight e he := F.straight e (h he)
  push e he := F.push e (h he)
  places j e he := F.places j e (h he)
section slice
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}
lemma vol_pos (hA : 0 < A) (s : Slc A t S) : 0 < LV S A t := by
  have c : Continuous fun x => Lr S t x * Lb S t x ^ 3 := by
    have a := s.B.exp.cont; have b := s.r.1
    simp only [s.b.2] at a; fun_prop
  exact intervalIntegral.intervalIntegral_pos_of_pos (c.intervalIntegrable _ _) (fun x => mul_pos (s.r.2.2 x) (pow_pos (s.b.1 x) 3)) hA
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
end LCC18
