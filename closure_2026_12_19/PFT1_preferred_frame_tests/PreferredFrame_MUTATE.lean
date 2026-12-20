/-
PFT1 false twin: three false claims, each must fail to compile. Expected: exactly three errors, exit 1.
-/
import Mathlib

namespace PFT1M

noncomputable def alpha1 (a b : ℝ) : ℝ := 4 * (a - 2 * b) / (b - 1)
noncomputable def gratio (a b l : ℝ) : ℝ := (2 - a) / (2 + b + 3 * l)
def survives (c0 o1 o2 o3 o4 : Bool) : Bool := c0 && o1 && o2 && o3 && o4

/-- FALSE: alpha1 vanishes for every alpha at beta = 0. -/
theorem alpha1_always_zero (a : ℝ) : alpha1 a 0 = 0 := by
  unfold alpha1; ring

/-- FALSE: G_cos = G_N for every lambda'. -/
theorem gratio_always_one (l : ℝ) : gratio 0 0 l = 1 := by
  unfold gratio; field_simp

/-- FALSE: the word without the O4 premise. -/
theorem word_without_o4 (c0 o1 o2 o3 o4 : Bool) (h0 : c0 = true) (h1 : o1 = true) (h2 : o2 = true)
    (h3 : o3 = true) : survives c0 o1 o2 o3 o4 = true := by
  subst h0 h1 h2 h3; rfl

end PFT1M
