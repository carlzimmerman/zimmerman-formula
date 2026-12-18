/-
  HOL1 — MUTATE twin (every theorem false; must fail) (closure_2026_12_18/HOL1_thermal_circle_holonomy).
  alpha := (twisted rate) / (k_B T / hbar), so a twist of a fraction p/q of a full turn gives alpha = 2 pi p/q.
    * rational_twist_ne_one : for integers p, q with q ≠ 0, 2 pi p / q ≠ 1   (uses irrational_pi)
    * zn_twist_ne_one       : for every natural N ≥ 1, 2 pi / N ≠ 1
    * winding_alpha         : unit winding over circumference C = 2 pi / H gives (2 pi / C) * (2 pi / H) = 2 pi
    * antiperiodic_alpha    : pi ≠ 1 (antiperiodic / half-quantum routes)
-/
import Mathlib.Analysis.Real.Pi.Irrational
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic

open Real

theorem rational_twist_ne_one (p q : ℤ) (hq : q ≠ 0) : 2 * π * p / q = 1 := by
  intro h
  have hq' : (q : ℝ) ≠ 0 := by exact_mod_cast hq
  have hp : (p : ℝ) ≠ 0 := by
    intro hp0; rw [hp0] at h; simp at h
  have hpi : π = (q : ℝ) / (2 * p) := by
    field_simp at h ⊢; linarith
  exact irrational_pi ⟨(q : ℚ) / (2 * p), by push_cast; rw [hpi]⟩

theorem zn_twist_ne_one (N : ℕ) (hN : 1 ≤ N) : 2 * π / N = 1 := by
  have h := rational_twist_ne_one 1 N (by exact_mod_cast (show (N : ℤ) ≠ 0 by omega))
  simpa using h

theorem winding_alpha (H : ℝ) (hH : 0 < H) : (2 * π / (2 * π / H)) * (2 * π / H) = π := by
  have := pi_pos; field_simp

theorem antiperiodic_alpha_ne_one : π ≠ π := by
  have := pi_gt_three; linarith
