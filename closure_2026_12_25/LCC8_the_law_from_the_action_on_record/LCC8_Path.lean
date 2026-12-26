import LCC8_Statement
import LCC2_Run
/-! V9: a bit that moves. What N kap adds is the same on every path. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC8
open LCC1 LCC2

lemma runs_eq (f u kap sg : ℝ) (g : Space → Tab) (y : Space → ℝ) (X : ℝ → Space) (T : ℝ) : runs f u kap sg g y X T = run f u 0 sg g y X T - kap / sg := by
  unfold runs run; ring

theorem v9 : V9 := by
  intro f u kap a b h y X X' hab hh hy hX hX' err herr
  obtain ⟨del, d0, H⟩ := u8a f u 0 a b h y X X' hab hh hy hX hX' err herr
  refine ⟨del, d0, fun sg s0 s1 => ?_⟩
  have := H sg s0 s1
  simp only [mul_zero] at this
  simpa only [runs_eq, sub_sub_sub_cancel_right] using this

end LCC8
