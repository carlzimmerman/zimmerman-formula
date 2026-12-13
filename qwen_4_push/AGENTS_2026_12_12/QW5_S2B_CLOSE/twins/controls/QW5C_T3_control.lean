import QW5C_WLSC

/-! CONTROL T3: the frozen `WLSC`, proved. Must COMPILE. -/

noncomputable section
open MeasureTheory Filter Topology
open QW5.S2bBuild
namespace QW5.S2bClose

theorem control_wlsc (K : SOB1.Coef) (a b : ℝ) : WLSC K a b := wlsc K a b

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
