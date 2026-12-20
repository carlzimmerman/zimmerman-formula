/-
PFT1 — finite statements behind the lane (charter FROZEN_CRITERIA.md, Lean section (a)–(d); (a) corrected, see
PFT1_RESULT.md). Physics premises enter as explicit hypotheses; no axiom declarations. Information only; frozen v3s
kappa = 1/2 FITTED.

(a) Khronometric alpha1 = 4(alpha - 2 beta)/(beta - 1) (exact form; BPS eq. (91) is its leading order): it vanishes
    when alpha = 2 beta, and equals -4 alpha when beta = 0 (the CONE1 map has BPS beta = 0).
(b) G_cos/G_N = (2 - alpha)/(2 + beta + 3 lambda'); at alpha = beta = 0 its distance from 1 is at most 3 lambda'/2,
    and the candidate lambda' = 1e-3 meets the BBN bound 1/8.
(c) xi = 1 (coefficient of R) gives tensor speed 1.
(d) The word: FRAME-SURVIVES exactly when C0 and the four observable checks pass.
-/
import Mathlib

namespace PFT1

/-- (a) Exact khronometric alpha1. -/
noncomputable def alpha1 (a b : ℝ) : ℝ := 4 * (a - 2 * b) / (b - 1)

theorem alpha1_vanishes (b : ℝ) : alpha1 (2 * b) b = 0 := by
  unfold alpha1; ring

theorem alpha1_at_beta_zero (a : ℝ) : alpha1 a 0 = -4 * a := by
  unfold alpha1; ring

/-- (b) Cosmological over Newtonian G. -/
noncomputable def gratio (a b l : ℝ) : ℝ := (2 - a) / (2 + b + 3 * l)

theorem gratio_close (l : ℝ) (hl : 0 ≤ l) : |gratio 0 0 l - 1| ≤ 3 * l / 2 := by
  unfold gratio
  have hpos : (0 : ℝ) < 2 + 0 + 3 * l := by linarith
  have e : (2 - 0) / (2 + 0 + 3 * l) - 1 = -(3 * l) / (2 + 3 * l) := by
    field_simp; ring
  rw [e, abs_div, abs_neg, abs_of_nonneg (by linarith : (0:ℝ) ≤ 3 * l), abs_of_pos (by linarith : (0:ℝ) < 2 + 3 * l)]
  rw [div_le_div_iff₀ (by linarith) (by norm_num)]
  nlinarith

theorem candidate_bbn : |gratio 0 0 (1 / 1000) - 1| ≤ 1 / 8 := by
  have h := gratio_close (1 / 1000) (by norm_num)
  linarith [show 3 * (1 / 1000 : ℝ) / 2 ≤ 1 / 8 by norm_num]

/-- (c) Tensor speed squared equals the coefficient of R relative to K_ij K^ij. -/
noncomputable def cT (xi : ℝ) : ℝ := Real.sqrt xi

theorem cT_luminal : cT 1 = 1 := by
  unfold cT; exact Real.sqrt_one

/-- (d) The word as a function of the checks. -/
def survives (c0 o1 o2 o3 o4 : Bool) : Bool := c0 && o1 && o2 && o3 && o4

theorem conditional_word (c0 o1 o2 o3 o4 : Bool) (h0 : c0 = true) (h1 : o1 = true) (h2 : o2 = true)
    (h3 : o3 = true) (h4 : o4 = true) : survives c0 o1 o2 o3 o4 = true := by
  subst h0 h1 h2 h3 h4; rfl

end PFT1
