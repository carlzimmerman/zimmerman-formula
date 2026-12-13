import Mathlib

namespace QW5NormTwinMono

/-- TWIN (must FAIL on content): claims the held carrier is antitone in the
    charge amplitude, i.e. that distinct amounts give the same ordering reversed. -/
theorem held_C_antitone_bad (x : ℝ) (hx : x ≠ 0) :
    ∀ a b : ℝ, 0 ≤ a → 0 ≤ b → a < b →
      b ^ 2 / (b + x ^ 2) - 1 < a ^ 2 / (a + x ^ 2) - 1 := by
  intro a b ha hb hab
  have hx2 : 0 < x ^ 2 := sq_pos_of_ne_zero hx
  have hda : 0 < a + x ^ 2 := by positivity
  have hdb : 0 < b + x ^ 2 := by positivity
  have hdiff : b ^ 2 / (b + x ^ 2) - (a ^ 2 / (a + x ^ 2))
      = ((b - a) * (a * b + x ^ 2 * (a + b))) / ((b + x ^ 2) * (a + x ^ 2)) := by
    field_simp
    ring
  have hpos : 0 < b ^ 2 / (b + x ^ 2) - (a ^ 2 / (a + x ^ 2)) := by
    rw [hdiff]
    have h1 : 0 < b - a := by linarith
    have h2 : 0 < a * b + x ^ 2 * (a + b) := by
      have hab0 : 0 ≤ a * b := mul_nonneg ha hb
      have hsum : 0 < a + b := by linarith
      have hxterm : 0 < x ^ 2 * (a + b) := mul_pos hx2 hsum
      linarith
    positivity
  linarith

end QW5NormTwinMono

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
