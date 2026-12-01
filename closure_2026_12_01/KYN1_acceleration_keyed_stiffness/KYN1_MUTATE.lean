/-
KYN1 MUTATE twin: the two wrong steps must fail to compile (exit 1).
  TW2 flipped convexity sign: from -h0 >= J1 - g1 J1' claim h0 >= g1 J1' - J1 (false: h0 = -1, J1 = 0, Jp1 = 0, g1 = 0).
  Wrong PAPER68 limit: A_par/(1 - A_par) = (1+x)^2 (drops the -1; false at x = 1: 3 vs 4).
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

theorem flipped_bound (h0 J1 Jp1 g1 : ℝ) (hconv : -h0 ≥ J1 - g1 * Jp1) :
    h0 ≥ g1 * Jp1 - J1 := by linarith

theorem wrong_paper68_limit (x : ℝ) (hx : 0 < x) :
    (x * (2 + x) / (1 + x)^2) / (1 - x * (2 + x) / (1 + x)^2) = (1 + x)^2 := by
  have h : (1 + x) ≠ 0 := by linarith
  have h2 : 1 - x * (2 + x) / (1 + x)^2 = 1 / (1 + x)^2 := by field_simp; ring
  rw [h2]
  field_simp
  ring
