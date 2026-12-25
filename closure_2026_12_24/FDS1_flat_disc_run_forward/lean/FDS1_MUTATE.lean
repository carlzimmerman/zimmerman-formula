import Mathlib

/-! FDS1's false twins: every statement below is changed and must be refused. -/

namespace FDS1M

theorem rest_is_the_law (g eps : ℝ) (hg : 0 ≤ g) : g - (g / (1 + g) + eps * g) = g * (g / (1 + g) + eps) := by
  have h : (1 + g) ≠ 0 := by positivity
  field_simp
  ring

theorem share_unique (r1 r2 f1 f2 a s b t : ℝ) (ha : a ≠ 0)
    (h1 : a * ((1 - s) * r1 + s * f1) = b * ((1 - t) * r1 + t * f1))
    (h2 : a * ((1 - s) * r2 + s * f2) = b * ((1 - t) * r2 + t * f2)) : a = b ∧ s = t := by
  constructor <;> nlinarith

theorem step_limit (w dt : ℝ) (hw : 0 < w) (hdt : 0 < dt) : -2 < 2 - (w * dt) ^ 2 ↔ w * dt < 3 := by
  have h : 0 < w * dt := mul_pos hw hdt
  constructor
  · intro H; nlinarith
  · intro H; nlinarith

theorem meeting_warmth (u v q : ℝ) : (u ^ 2 + v ^ 2) / 2 - ((u - q / 2 * (u - v)) ^ 2 + (v + q / 2 * (u - v)) ^ 2) / 2 = q * (2 - q) / 2 * (u - v) ^ 2 := by ring

end FDS1M
