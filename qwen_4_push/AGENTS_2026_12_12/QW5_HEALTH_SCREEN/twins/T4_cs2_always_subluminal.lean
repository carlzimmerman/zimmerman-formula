import QW5HS_HealthScreen
import Mathlib.Tactic

/-! T4 — twin of L16/L17 (FROZEN_CRITERIA section 6). MUTATION: the claim that `c_s^2 <= 1` holds under
the record's own hypotheses `0 < eps`, `0 < alpha < 2` alone — i.e. that the sub-luminal clause comes free.
False at (eps, alpha) = (1, 1/10), where cs2 = 19/5 > 1 (K10/K14). This must NOT compile. -/

noncomputable section

namespace TwinT4subluminal

open QW5HS

theorem twin_cs2_always_subluminal (eps alpha : ℝ) (he : 0 < eps) (ha : 0 < alpha) (ha2 : alpha < 2) :
    cs2 eps alpha ≤ 1 := by
  unfold cs2
  have hden : (0 : ℝ) < alpha * (2 + 3 * eps) := by positivity
  have h : eps * (2 - alpha) ≤ alpha * (2 + 3 * eps) := by nlinarith
  exact div_le_one_of_le₀ h hden.le

end TwinT4subluminal
