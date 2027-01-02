/- TSD1: the action's threshold read as a surface density.
   D0 = 0.08/1.08 gives g_thr = D0/(1-D0) a0 = 0.08 a0 exactly; the line scales with a0;
   sabotage X1 (three times the line) calls every body unlit that the true line calls unlit.
   Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
import Mathlib

theorem d0_ratio : ((0.08:ℝ)/1.08) / (1 - 0.08/1.08) = 0.08 := by norm_num

theorem line_scales (a0 G : ℝ) (hG : 0 < G) (ha : 0 < a0) :
    0 < 0.08 * a0 / (2 * Real.pi * G) := by
  have : 0 < 2 * Real.pi * G := by positivity
  positivity

theorem x1_keeps_unlit (S thr : ℝ) (ht : 0 < thr) (h : S < thr) : S < 3 * thr := by linarith

theorem lit_is_monotone (S S' thr : ℝ) (h : thr ≤ S) (hS : S ≤ S') : thr ≤ S' := le_trans h hS
