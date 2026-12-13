import QW5Chain5Core

/-! TWIN T3 (must FAIL on content): the moving-surface law with the surface's relative motion `-V`
dropped. The real `surface_law` carries `4 pi U^2 N (Udot - V(U))`; this twin claims
`4 pi U^2 N Udot` from the same hypotheses, which is false whenever `V != 0`. Control:
controls/control_T3_surface_no_V.lean (the real law). -/

namespace QW5Chain5

open Set

theorem twin_surface_drops_V {Q : ℝ → ℝ → ℝ} {Qt Qu V : ℝ → ℝ → ℝ} {U : ℝ → ℝ} {Udot N τ : ℝ}
    (h1 : ∀ t y, HasDerivAt (fun s => Q s y) (Qt t y) t)
    (h2 : ∀ t y, HasDerivAt (Q t) (Qu t y) y)
    (c1 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qt p.1 p.2) (t, y))
    (c2 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qu p.1 p.2) (t, y))
    (hU : HasDerivAt U Udot τ)
    (hN : Qu τ (U τ) = 4 * Real.pi * (U τ) ^ 2 * N)
    (hE1 : ∀ t y, Qt t y + Qu t y * V t y = 0) :
    HasDerivAt (fun t => Q t (U t)) (4 * Real.pi * (U τ) ^ 2 * N * Udot) τ := by
  have h := surface_law h1 h2 c1 c2 hU hN hE1
  simpa using h

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
