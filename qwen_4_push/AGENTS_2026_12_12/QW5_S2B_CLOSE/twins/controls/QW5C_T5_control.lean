import QW5C_Min

/-! CONTROL T5: `ExistsUniqueMin` from the named residual, proved. Must COMPILE. -/

noncomputable section
open MeasureTheory Filter Topology
open QW5.S2bBuild
namespace QW5.S2bClose

theorem control_min (K : SOB1.Coef) (a b : ℝ) (ell : H a b →L[ℝ] ℝ)
    (h : WeakSeqCompact a b) : ExistsUniqueMin K a b ell :=
  existsUniqueMin_of_weakSeqCompact K a b ell h

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
