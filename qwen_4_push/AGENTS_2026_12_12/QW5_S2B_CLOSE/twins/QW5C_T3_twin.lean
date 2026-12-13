import QW5C_WLSC

/-! TWIN T3: `WLSC` with the inequality REVERSED (`liminf <= Q x` instead of `Q x <= liminf`).
Must FAIL to compile. -/

noncomputable section
open MeasureTheory Filter Topology
open QW5.S2bBuild
namespace QW5.S2bClose

theorem twin_wlsc_rev (K : SOB1.Coef) (a b : ℝ) :
    ∀ (x : H a b) (xn : ℕ → H a b),
      (∀ ell : H a b →L[ℝ] ℝ, Tendsto (fun n => ell (xn n)) atTop (𝓝 (ell x))) →
        liminf (fun n => Qfun K (xn n)) atTop ≤ Qfun K x := by
  intro x xn hconv
  have h := wlsc K a b x xn hconv
  linarith

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
