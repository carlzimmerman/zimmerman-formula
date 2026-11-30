/-
NLX1 MUTATE twin: wrong copies of the NLX1 cores. Every theorem must FAIL to compile (exit 1).
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

-- MT1: nu replaced by 1 + nu (y = yN (2 + s)/2); the law must not follow
theorem law_identity_wrong (yN s : ℝ) (hy : 0 < yN) (hs : s ^ 2 = 1 + 4 / yN) :
    (yN * (2 + s) / 2) ^ 2 = yN * (1 + yN * (2 + s) / 2) := by
  have h : yN * s ^ 2 = yN + 4 := by rw [hs]; field_simp
  linear_combination (yN / 4) * h

-- EdS with psi_dot = -H (wrong factor)
theorem eds_psidot_wrong (t : ℝ) (ht : t ≠ 0) : -3 * (2 / (3 * t)) ^ 2 * t = -1 * (2 / (3 * t)) := by
  field_simp <;> ring

-- MT0: sign change claimed at g = p (drops the factor 2)
theorem sign_change_wrong (g p : ℝ) (hg : 0 ≤ g) (hp : 0 ≤ p) : 4 * g ^ 2 - p ^ 2 = 0 ↔ g = p := by
  constructor
  · intro h
    have h2 : (2 * g - p) * (2 * g + p) = 0 := by linear_combination h
    rcases mul_eq_zero.mp h2 with h3 | h3 <;> linarith
  · intro h; subst h; ring

-- the stated law claimed non-negative below 1/2
theorem stated_law_wrong (y s : ℝ) (hy : 0 < y) (hy2 : y < 1 / 2) (hs0 : 0 ≤ s)
    (hs : s ^ 2 = 1 + 4 / y) : 0 ≤ y * (3 - s) / 2 := by
  nlinarith

-- restoring nu with the wrong power
theorem restore_nu_wrong (y : ℝ) (hy : 0 < y) : (1 - 1 / (1 + y) ^ 2) * y = y ^ 2 / (1 + y) := by
  have : (1 + y) ≠ 0 := by linarith
  field_simp <;> ring

-- ghost denied: the kinetic form claimed non-negative
theorem ghost_wrong : ∀ a b : ℝ, 0 ≤ 2 * a * b := by
  intro a b; nlinarith [sq_nonneg a, sq_nonneg b]

theorem ghost_det_wrong : Matrix.det !![(0 : ℝ), 1; 1, 0] = 1 := by
  simp [Matrix.det_fin_two]
