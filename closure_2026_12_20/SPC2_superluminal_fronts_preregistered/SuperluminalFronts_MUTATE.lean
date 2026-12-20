/- SPC2 false twin: three false claims; must fail with exactly three errors. -/
import Mathlib

namespace SPC2F

-- false: a 1/k^2 approach does not give agreement at every k
theorem front_limit_everywhere (v : ℝ → ℝ) (c A : ℝ) (hA : 0 ≤ A)
    (h : ∀ k > 0, |v k ^ 2 - c ^ 2| ≤ A / k ^ 2) : ∀ k > 0, v k ^ 2 = c ^ 2 := by
  intro k hk
  nlinarith [h k hk, abs_nonneg (v k ^ 2 - c ^ 2)]

-- false: negative discriminant still gives a real root
theorem root_without_discriminant (b c0 : ℝ) (hb : 0 < b) (hc : 0 < c0) (hD : b ^ 2 < 4 * c0) :
    ∃ X : ℝ, X ^ 2 - b * X + c0 = 0 := by
  exact ⟨b / 2, by nlinarith⟩

-- false: chaining keeps the band d
theorem agree_chain_tight (a b c d : ℝ) (h1 : |a - b| ≤ d) (h2 : |b - c| ≤ d) : |a - c| ≤ d := by
  calc |a - c| = |(a - b) + (b - c)| := by ring_nf
    _ ≤ |a - b| + |b - c| := abs_add_le _ _
    _ ≤ d := by linarith

end SPC2F
