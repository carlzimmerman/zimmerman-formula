import QW5HS_HealthScreen
import Mathlib.Tactic

/-! T2 — twin of L15 (FROZEN_CRITERIA section 6). MUTATION: the claim that health implies `0 < eps`,
i.e. that the record's own region `{0 < eps, 0 < alpha < 2}` is the WHOLE healthy domain. False at
(eps, alpha) = (-1, 1), where Akin = 4 > 0 and Bgrad = 4 > 0 (K14): the ghost-band exclusion does not
follow from the two sign tests. This must NOT compile. -/

noncomputable section

namespace TwinT2posEps

open QW5HS

theorem twin_health_implies_pos_eps (eps alpha : ℝ) (he : eps ≠ 0) (ha : alpha ≠ 0)
    (h : 0 < Akin eps ∧ 0 < Bgrad alpha) : 0 < eps := by
  by_contra hle
  push_neg at hle
  have hA : 0 < Akin eps := h.1
  have hA' : 0 < 4 * (2 + 3 * eps) / eps := by
    have e : Akin eps = 4 * (2 + 3 * eps) / eps := by unfold Akin; ring
    rwa [e] at hA
  -- the mutation's proof attempt: it needs the ghost band to be excluded, which it is not
  nlinarith [hA', hle]

end TwinT2posEps
