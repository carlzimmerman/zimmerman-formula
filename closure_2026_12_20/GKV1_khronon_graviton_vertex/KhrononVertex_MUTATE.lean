/-
GKV1 false twin: three false claims; each proof attempt must fail (exactly three errors, exit 1).
-/
import Mathlib

namespace GKV1F

open Matrix

/-- F1 (false): the factor-3 band maps to a factor-2 band under inversion. -/
theorem band_symm_false (r : ℝ) (hr : 0 < r) (h1 : 1/3 ≤ r) (h2 : r ≤ 3) : 1/r ≤ 2 := by
  rw [div_le_iff₀ hr]; linarith

/-- F2 (false): chained bands add instead of multiply. -/
theorem band_chain_false (r₁ r₂ a b : ℝ) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (h1u : r₁ ≤ a) (h2u : r₂ ≤ b) (h1 : 0 < r₁) (h2 : 0 < r₂) : r₁ * r₂ ≤ a + b := by
  nlinarith

/-- F3 (false): the rotated polarisation is transverse to the unrotated direction. -/
theorem rotated_transverse_false (R ε : Matrix (Fin 3) (Fin 3) ℝ) (n : Fin 3 → ℝ)
    (hR : Rᵀ * R = 1) (hε : ε *ᵥ n = 0) :
    (R * ε * Rᵀ) *ᵥ n = 0 := by
  rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, hε]

end GKV1F
