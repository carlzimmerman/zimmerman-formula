import GCW1

/-! GCW1 twin T3: W4 (b) with agreement claimed at every point of the chart space, not only on `D6 Uall`.
Must FAIL: the cited premise says nothing off `D6 Uall`.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open Real Set

namespace GCW1

theorem twin_T3 (s M Lam K : ℝ) (E1 E2 : Fin 4 → Fin 4 → BHS1.A5.X → ℝ)
    (h1 : GRAVCERT.Horizon.HilbertVariationAll s M Lam K E1)
    (h2 : GRAVCERT.Horizon.HilbertVariationAll s M Lam K E2) :
    ∀ x : BHS1.A5.X, ∀ m n, E1 m n x = E2 m n x := by -- planted
  intro x hx m n
  rw [h1 x hx m n, h2 x hx m n]

end GCW1
