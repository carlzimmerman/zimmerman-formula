import Mathlib

namespace QW5NormCtrlMono

/-- CONTROL (must COMPILE): the held carrier is strictly increasing in the
    charge amplitude. -/
theorem held_C_strictMono {x : ℝ} (hx : x ≠ 0) :
    StrictMonoOn (fun T : ℝ => T ^ 2 / (T + x ^ 2) - 1) (Set.Ici 0) := by
  intro a ha b hb hab
  have ha0 : 0 ≤ a := ha
  have hb0 : 0 ≤ b := hb
  have hx2 : 0 < x ^ 2 := sq_pos_of_ne_zero hx
  have hda : 0 < a + x ^ 2 := by positivity
  have hdb : 0 < b + x ^ 2 := by positivity
  have hden : 0 < (b + x ^ 2) * (a + x ^ 2) := by positivity
  have hnum : 0 < (b - a) * (a * b + x ^ 2 * (a + b)) := by
    have h1 : 0 < b - a := by linarith
    have h2 : 0 < a * b + x ^ 2 * (a + b) := by
      have hab0 : 0 ≤ a * b := mul_nonneg ha0 hb0
      have hsum : 0 < a + b := by linarith
      have hxterm : 0 < x ^ 2 * (a + b) := mul_pos hx2 hsum
      linarith
    positivity
  have hdiff : b ^ 2 / (b + x ^ 2) - 1 - (a ^ 2 / (a + x ^ 2) - 1)
      = ((b - a) * (a * b + x ^ 2 * (a + b))) / ((b + x ^ 2) * (a + x ^ 2)) := by
    field_simp
    ring
  have hpos : 0 < b ^ 2 / (b + x ^ 2) - 1 - (a ^ 2 / (a + x ^ 2) - 1) := by
    rw [hdiff]
    positivity
  linarith

end QW5NormCtrlMono

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
