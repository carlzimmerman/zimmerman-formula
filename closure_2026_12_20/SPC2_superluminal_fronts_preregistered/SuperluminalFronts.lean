/-
SPC2 certificate (FROZEN_CRITERIA.md, Lean (a)-(c)). Physics premises enter as explicit hypotheses; no axioms declared.
(a) a 1/k^2 approach to the front gives the limit: past k = sqrt(A/eps) + 1 the deviation is at most eps.
(b) X^2 - b X + c0 = 0 with b > 0, c0 > 0, b^2 >= 4 c0 has both roots real and positive.
(c) agreement chaining: |a - b| <= d and |b - c| <= d give |a - c| <= 2 d.
-/
import Mathlib

namespace SPC2

theorem front_limit (v : ℝ → ℝ) (c A ε : ℝ) (hA : 0 ≤ A) (hε : 0 < ε)
    (h : ∀ k > 0, |v k ^ 2 - c ^ 2| ≤ A / k ^ 2) :
    ∀ k ≥ Real.sqrt (A / ε) + 1, |v k ^ 2 - c ^ 2| ≤ ε := by
  intro k hk
  have hs : 0 ≤ Real.sqrt (A / ε) := Real.sqrt_nonneg _
  have hk1 : 1 ≤ k := by linarith
  have hkpos : 0 < k := by linarith
  have hk2 : Real.sqrt (A / ε) ≤ k := by linarith
  have hsq : A / ε ≤ k ^ 2 := by
    have h0 : 0 ≤ A / ε := div_nonneg hA hε.le
    calc A / ε = Real.sqrt (A / ε) ^ 2 := (Real.sq_sqrt h0).symm
      _ ≤ k ^ 2 := by gcongr
  have hk2pos : 0 < k ^ 2 := by positivity
  have hAk : A / k ^ 2 ≤ ε := by
    rw [div_le_iff₀ hk2pos]
    rw [div_le_iff₀ hε] at hsq
    linarith
  exact (h k hkpos).trans hAk

theorem roots_real_positive (b c0 : ℝ) (hb : 0 < b) (hc : 0 < c0) (hD : 4 * c0 ≤ b ^ 2) :
    let s := Real.sqrt (b ^ 2 - 4 * c0)
    ((b + s) / 2) ^ 2 - b * ((b + s) / 2) + c0 = 0 ∧ ((b - s) / 2) ^ 2 - b * ((b - s) / 2) + c0 = 0 ∧
      0 < (b - s) / 2 ∧ (b - s) / 2 ≤ (b + s) / 2 := by
  intro s
  have h0 : 0 ≤ b ^ 2 - 4 * c0 := by linarith
  have hs2 : s ^ 2 = b ^ 2 - 4 * c0 := Real.sq_sqrt h0
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hslt : s < b := by
    have : s ^ 2 < b ^ 2 := by rw [hs2]; linarith
    nlinarith
  refine ⟨by nlinarith [hs2], by nlinarith [hs2], by linarith, by linarith⟩

theorem agree_chain (a b c d : ℝ) (h1 : |a - b| ≤ d) (h2 : |b - c| ≤ d) : |a - c| ≤ 2 * d := by
  calc |a - c| = |(a - b) + (b - c)| := by ring_nf
    _ ≤ |a - b| + |b - c| := abs_add_le _ _
    _ ≤ 2 * d := by linarith

end SPC2

#print axioms SPC2.front_limit
#print axioms SPC2.roots_real_positive
#print axioms SPC2.agree_chain
