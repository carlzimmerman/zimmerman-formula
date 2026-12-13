import QW5Chain5Core

/-! CONTROL T3 (must COMPILE): twin T3 with the mutation undone -- the real surface law. -/

namespace QW5Chain5

open Set

theorem control_surface_law {Q : ℝ → ℝ → ℝ} {Qt Qu V : ℝ → ℝ → ℝ} {U : ℝ → ℝ} {Udot N τ : ℝ}
    (h1 : ∀ t y, HasDerivAt (fun s => Q s y) (Qt t y) t)
    (h2 : ∀ t y, HasDerivAt (Q t) (Qu t y) y)
    (c1 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qt p.1 p.2) (t, y))
    (c2 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qu p.1 p.2) (t, y))
    (hU : HasDerivAt U Udot τ)
    (hN : Qu τ (U τ) = 4 * Real.pi * (U τ) ^ 2 * N)
    (hE1 : ∀ t y, Qt t y + Qu t y * V t y = 0) :
    HasDerivAt (fun t => Q t (U t)) (4 * Real.pi * (U τ) ^ 2 * N * (Udot - V τ (U τ))) τ :=
  surface_law h1 h2 c1 c2 hU hN hE1

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
