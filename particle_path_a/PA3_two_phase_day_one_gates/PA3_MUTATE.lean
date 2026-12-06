-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
-- PA3_MUTATE: each statement falsified; must fail to compile in every theorem.
/-
PA3 algebra certificate (particle_path_a/PA3_two_phase_day_one_gates). Algebra only: no number, no gate word.
  n3_map:      m^4 sigma^3 < c rho  <->  m^4 / c < rho / sigma^3     (PA2's rule is the n = 3 cut, C = m^4 / c)
  accel_equiv: (1 + R) x < g  <->  x < g / (1 + R), R > -1          (family A on all matter = on baryons at g/(1+R))
  nest:        C1 <= C2, s >= 0, rho > C2 s  ->  rho > C1 s          (the condensed set grows as C falls)
  log_form:    rho > C sigma^n  <->  log rho - n log sigma > log C   (the order parameter q_n)
  shapiro:     2 * Phi * L / c with Phi = v^2 / c^2 equals 2 v^2 L / c^3
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

theorem n3_map (m σ c ρ : ℝ) (hm : 0 < m) (hs : 0 < σ) (hc : 0 < c) (hr : 0 < ρ) :
    m ^ 4 * σ ^ 3 < c * ρ ↔ m ^ 3 / c < ρ / σ ^ 3 := by
  have h3 : 0 < σ ^ 3 := by positivity
  rw [div_lt_div_iff₀ hc h3]
  constructor <;> intro h <;> linarith [mul_comm c ρ]

theorem accel_equiv (R x g : ℝ) (hR : -1 < R) : (1 + R) * x < g ↔ x < g * (1 + R) := by
  have h : 0 < 1 + R := by linarith
  rw [lt_div_iff₀ h]; constructor <;> intro h' <;> linarith [mul_comm (1 + R) x]

theorem nest (C1 C2 s ρ : ℝ) (h12 : C1 ≤ C2) (hs : 0 ≤ s) (h : ρ > C1 * s) : ρ > C2 * s := by
  have : C1 * s ≤ C2 * s := mul_le_mul_of_nonneg_right h12 hs
  linarith

theorem log_form (ρ C σ n : ℝ) (hr : 0 < ρ) (hC : 0 < C) (hs : 0 < σ) :
    C * σ ^ n < ρ ↔ Real.log C < Real.log ρ + n * Real.log σ := by
  have hp : 0 < σ ^ n := Real.rpow_pos_of_pos hs n
  have hl : Real.log (C * σ ^ n) = Real.log C + n * Real.log σ := by
    rw [Real.log_mul hC.ne' hp.ne', Real.log_rpow hs]
  rw [← Real.log_lt_log_iff (mul_pos hC hp) hr, hl]
  constructor <;> intro h <;> linarith

theorem shapiro (v L c : ℝ) (hc : c ≠ 0) : 2 * (v ^ 2 / c ^ 2) * L / c = v ^ 2 * L / c ^ 3 := by
  field_simp
