import LCC19_Grow
import LCC19_One
/-! WHAT THE CLASS DOES NOT ASK, THE ACTION GIVES: k_ij and the helper's spreading have one continuous slope in every motion of the wider class. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
theorem smooth_bend {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) :
    Soft 1 J S.bend ∧ Soft 1 J (LCC9.spread S.l) :=
  ⟨fun e he => contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => by exact_mod_cast bend_c1 M he oJ hA hK i j, fun e he => by exact_mod_cast spread_c1 M he oJ hA hK⟩
#print axioms smooth_bend
end LCC19
