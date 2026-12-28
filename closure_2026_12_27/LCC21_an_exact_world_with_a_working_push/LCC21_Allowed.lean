import LCC21_Allow4
import LCC21_Force
/-! THE ACTION ON RECORD ALLOWS every resting world of flat sheets whose equations hold at each height: it is stationary under every change of every field, all ten parts of the metric among them. -/
open MeasureTheory Set
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
variable {s : Sheet} {r A : ℝ} {w : Law} {M0 m0 Ms ms : ℝ → ℝ} {tau : ℝ}
theorem allowed (hA : 0 < A) (g : Good s r A) (hw : ContDiff ℝ 1 w.thr) (h : Heap A M0 m0 Ms ms) (E : Eqs w s r tau M0 m0 Ms ms) (J : Set ℝ) :
    LCC12.Steady w (heap M0 m0 Ms ms) J (s.story r).F (s.story r).l := by
  obtain ⟨a1, a2, a3, a4, a5, a6, a7, a8, a9, a10⟩ := fields_none hA g hw h E (J := J)
  exact ⟨a1, a2, a3, a4, a5, a6, a7, a8, a9, fun j V hV => places_none g hw h E j hV, a10⟩
end LCC21
