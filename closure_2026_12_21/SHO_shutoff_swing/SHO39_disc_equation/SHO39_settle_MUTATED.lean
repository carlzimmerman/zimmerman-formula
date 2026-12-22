/-
SHO39: what the settling rule does and does not promise. Algebra only; nothing here says the rule is true.
rule w N a c = N + w (a - N) + (1 - w) c     N Newton's pull, a the action's pull, c the extra pull of the round cloud, w the share settled
share u = 1 / (1 + u^2)                      u = (time of one orbit) x H0 / 0.02   (0.02 is FITTED)
-/
import Mathlib

namespace SHO39SettleM

noncomputable def rule (w N a c : ℝ) : ℝ := N + w * (a - N) + (1 - w) * c
noncomputable def share (u : ℝ) : ℝ := 1 / (1 + u ^ 2)

/-- Many turns: the rule is the action's own pull. -/
theorem settled (N a c : ℝ) : rule 1 N a c = N + c := by unfold rule; ring

/-- Few turns: the rule is Newton plus the round cloud. -/
theorem unsettled (N a c : ℝ) : rule 0 N a c = N + c := by unfold rule; ring

/-- Round body: the action gives the law, the cloud carries the law's extra pull, so the rule gives the law whatever the share. -/
theorem round_body (w N law : ℝ) : rule w N law (law - N) = law := by unfold rule; ring

/-- The rule never leaves the interval between its two end states. -/
theorem between (w N a c : ℝ) (h0 : 0 ≤ w) (h1 : w ≤ 1) :
    min a (N + c) ≤ rule w N a c ∧ rule w N a c ≤ max a (N + c) := by
  have e : rule w N a c = w * a + (1 - w) * (N + c) := by unfold rule; ring
  have h2 : 0 ≤ 1 - w := by linarith
  constructor
  · have ha := mul_le_mul_of_nonneg_left (min_le_left a (N + c)) h0
    have hc := mul_le_mul_of_nonneg_left (min_le_right a (N + c)) h2
    rw [e]; nlinarith
  · have ha := mul_le_mul_of_nonneg_left (le_max_left a (N + c)) h0
    have hc := mul_le_mul_of_nonneg_left (le_max_right a (N + c)) h2
    rw [e]; nlinarith

theorem share_pos (u : ℝ) : 0 < share u := by unfold share; positivity

theorem share_le_one (u : ℝ) : share u ≤ 1 := by
  unfold share
  rw [div_le_one (by positivity)]
  nlinarith [sq_nonneg u]

theorem share_zero : share 0 = 1 := by unfold share; norm_num

/-- Half settled exactly at the fitted orbit time. -/
theorem share_half : share 1 = 1 / 2 := by unfold share; norm_num

/-- Longer orbits are less settled. -/
theorem share_anti {u v : ℝ} (hu : 0 ≤ u) (h : u < v) : share v < share u := by
  unfold share
  apply one_div_lt_one_div_of_lt
  · positivity
  · nlinarith

/-- Far out, where orbits take ever longer, nothing is settled. -/
theorem share_far : Filter.Tendsto share Filter.atTop (nhds 0) := by
  have h : Filter.Tendsto (fun u : ℝ => 1 + u ^ 2) Filter.atTop Filter.atTop :=
    Filter.tendsto_atTop_add_const_left _ _ (Filter.tendsto_pow_atTop (by norm_num))
  have e : share = (fun u : ℝ => 1 + u ^ 2)⁻¹ := by
    funext u; simp [share, one_div]
  rw [e]; exact h.inv_tendsto_atTop

/-- The enclosed extra mass is NOT the same in the two states unless their pulls agree: the rule needs a source or sink for the difference. -/
theorem mass_changes (R G N a c : ℝ) (hR : 0 < R) (hG : 0 < G) (h : a - N ≠ c) :
    (a - N) * R ^ 2 / G ≠ c * R ^ 2 / G := by
  intro e
  apply h
  have hR2 : R ^ 2 ≠ 0 := by positivity
  have := (div_left_inj' hG.ne').mp e
  exact mul_right_cancel₀ hR2 this

#print axioms settled
#print axioms unsettled
#print axioms round_body
#print axioms between
#print axioms share_anti
#print axioms share_far
#print axioms mass_changes
end SHO39SettleM
