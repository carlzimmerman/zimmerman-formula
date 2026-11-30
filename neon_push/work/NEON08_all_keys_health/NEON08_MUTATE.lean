/-
NEON08 wrong twins for the Lean certificate. Each theorem below is FALSE and must fail to compile (exit 1).
  MT1a mut_drop_n2_identity: NEON07's Kc_pp with the (mu^2)'' term dropped is claimed equal to f.
  MT1b mut_drop_n2_forces: health with the n^2 term dropped is claimed to force m'' <= 0.
  MT2  mut_flip_vacuum: the BBN key with the sign of F' flipped is claimed healthy (0.81 F' < -F').
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

theorem mut_drop_n2_identity (u u1 u2 chi chi1 n : ℝ) (hu : u ≠ 0) :
    - 2 * (-2 * u1 / u ^ 3) * (n / (1 / u ^ 2)) * (chi * u)
      - (1 / u ^ 2) * (n / (1 / u ^ 2)) * (chi1 * u + chi * u1)
      + (1 / u ^ 2) * (chi * u) ^ 2
      = chi ^ 2 + n * (3 * chi * u1 - u * chi1) + n ^ 2 * (3 * u1 ^ 2 - u * u2) := by
  field_simp
  ring

theorem mut_drop_n2_forces (m m2 β γ F : ℝ) (hm : 0 < m)
    (h : ∀ n : ℝ, 0 ≤ n → β * n + γ < F) : m2 ≤ 0 := by
  have := h 0 le_rfl
  nlinarith

theorem mut_flip_vacuum (F : ℝ) (hF : 0 < F) : (81 / 100 : ℝ) * F < -F := by linarith
