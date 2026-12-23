/- Altered statements that must be REFUSED: the same proofs with one demand dropped or changed. -/
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-- false: without the field's demand (a shock keeps mass and momentum and is a jump) -/
theorem twin_without_field {k r1 u1 r2 u2 : ℝ} (hm : r1 * u1 = r2 * u2)
    (hp : k * r1 ^ 2 / 2 + r1 * u1 ^ 2 = k * r2 ^ 2 / 2 + r2 * u2 ^ 2) : k * (r1 - r2) ^ 3 = 0 := by
  linear_combination 2 * (r1 + r2) * hp - 2 * (r1 * u1 + r2 * u2) * hm

/-- false: with the pressure of another law (k r^2 in place of k r^2 / 2) -/
theorem twin_wrong_pressure {k r1 u1 r2 u2 : ℝ} (hm : r1 * u1 = r2 * u2)
    (hp : k * r1 ^ 2 + r1 * u1 ^ 2 = k * r2 ^ 2 + r2 * u2 ^ 2)
    (hf : u1 ^ 2 / 2 + k * r1 = u2 ^ 2 / 2 + k * r2) : k * (r1 - r2) ^ 3 = 0 := by
  linear_combination 2 * (r1 + r2) * hp - 4 * r1 * r2 * hf - 2 * (r1 * u1 + r2 * u2) * hm

/-- false: the momentum jump also keeps the field -/
theorem twin_example : (6 : ℝ) ^ 2 / 2 + 1 * 1 = (3 / 4) ^ 2 / 2 + 1 * 8 := by norm_num
