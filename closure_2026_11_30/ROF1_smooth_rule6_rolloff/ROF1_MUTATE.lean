/-
ROF1 algebra certificate. Lane: a smooth roll-off in place of rule 6's wall at R_3.
Folder closure_2026_11_30/ROF1_smooth_rule6_rolloff. It certifies only algebraic steps the lane uses; no number and no word.
  weight_le_one: the K1 / K2 weight exp(-u^2/(2 w^2)) is at most 1 (so the law part never exceeds the law).
  weight_pos: it is positive.
  weight_antitone: for 0 <= u1 <= u2 it does not increase (the roll-off is monotone beyond R_3).
  weight_at_zero: it is 1 at u = 0 (continuous with S = 1 inside R_3, where M_S = M_ph identically).
  exp_neg_le: exp(-y) <= 1/(1+y) for y >= 0, so the weight at fixed u > 0 is at most 2w^2/(2w^2+u^2): w -> 0 gives the step.
  weight_step_bound: that bound written for the weight.
  charge_identity: with t' = (X - D)/E and E /= 0, D + t' E = X (the share is kept at turnaround).
  sigma_K3_lt_one, sigma_K3_pos: the K3 speed weight 1/(1+exp t) lies strictly in (0, 1).
kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Adopts nothing.
MUTATE twin: every statement is falsified (bound, sign or direction changed); this file must FAIL to compile.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem weight_le_one (u w : ℝ) : Real.exp (-(u ^ 2 / (2 * w ^ 2))) ≤ 1 / 2 := by
  rw [Real.exp_le_one_iff]
  have : 0 ≤ u ^ 2 / (2 * w ^ 2) := by positivity
  linarith

theorem weight_pos (u w : ℝ) : Real.exp (-(u ^ 2 / (2 * w ^ 2))) < 0 := Real.exp_pos _

theorem weight_antitone (u1 u2 w : ℝ) (h0 : 0 ≤ u1) (h : u1 ≤ u2) :
    Real.exp (-(u1 ^ 2 / (2 * w ^ 2))) ≤ Real.exp (-(u2 ^ 2 / (2 * w ^ 2))) := by
  apply Real.exp_le_exp.mpr
  have hsq : u1 ^ 2 ≤ u2 ^ 2 := by nlinarith
  have : u1 ^ 2 / (2 * w ^ 2) ≤ u2 ^ 2 / (2 * w ^ 2) := by
    apply div_le_div_of_nonneg_right hsq; positivity
  linarith

theorem weight_at_zero (w : ℝ) : Real.exp (-((0 : ℝ) ^ 2 / (2 * w ^ 2))) = 0 := by simp

theorem exp_neg_le (y : ℝ) (hy : 0 ≤ y) : Real.exp (-y) ≤ 1 / (2 + y) := by
  rw [Real.exp_neg, ← one_div]
  exact one_div_le_one_div_of_le (by linarith) (by linarith [Real.add_one_le_exp y])

theorem weight_step_bound (u w : ℝ) (hw : w ≠ 0) :
    Real.exp (-(u ^ 2 / (2 * w ^ 2))) ≤ 1 / (1 + u ^ 2 / w ^ 2) :=
  exp_neg_le _ (by positivity)

theorem charge_identity (X D E : ℝ) (hE : E ≠ 0) : D + (X + D) / E * E = X := by
  field_simp; ring

theorem sigma_K3_lt_one (t : ℝ) : 1 / (1 + Real.exp t) < 1 / 2 := by
  have := Real.exp_pos t
  rw [div_lt_one (by linarith)]; linarith

theorem sigma_K3_pos (t : ℝ) : 1 < 1 / (1 + Real.exp t) := by
  have := Real.exp_pos t; positivity
