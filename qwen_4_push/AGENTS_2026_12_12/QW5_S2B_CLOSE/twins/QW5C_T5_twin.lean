import QW5C_Min

/-! TWIN T5: `ExistsUniqueMin` claimed WITHOUT the `WeakSeqCompact` hypothesis — the direct
method's compactness input is deleted from the statement. Must FAIL to compile (this is the
twin that shows the named residual is genuinely consumed). -/

noncomputable section
open MeasureTheory Filter Topology
open QW5.S2bBuild
namespace QW5.S2bClose

theorem twin_min_unconditional (K : SOB1.Coef) (a b : ℝ) (ell : H a b →L[ℝ] ℝ) :
    ExistsUniqueMin K a b ell := by
  have h : WeakSeqCompact a b := fun xn hb =>
    ⟨0, id, strictMono_id, fun ell => tendsto_const_nhds⟩
  exact existsUniqueMin_of_weakSeqCompact K a b ell h

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
