-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
-- MUTATE twin: each theorem altered (xi^3 in place of xi^4; m^3 in place of m^4; inequality reversed); must fail in each.
/-
PA5 algebra certificate (particle_path_a/PA5_pauli_limited_fermion_medium). Algebra only: no number, no gate word.
  dneff_identity: with m = K / (N alpha xi^3) (abundance fixed), the cap N alpha m^4 times (N alpha xi^4)^3 equals K^4,
                  so the ceiling scales as (Delta N_eff)^-3 and every other parameter cancels
  shift_rule:     a convention factor F on rho_max = c m^4 is undone by m -> m t with t^4 F = 1 (thresholds move by F^-1/4)
  gap_ratio:      0 < m_high < m_low  ->  1 < m_low / m_high   (GALAXIES AND CLUSTERS PULL APART reads a gap > 1)
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

theorem dneff_identity (N a xi K : ℝ) (hN : 0 < N) (ha : 0 < a) (hx : 0 < xi) :
    N * a * (K / (N * a * xi ^ 3)) ^ 4 * (N * a * xi ^ 3) ^ 3 = K ^ 4 := by
  field_simp

theorem shift_rule (c m F t : ℝ) (h : t ^ 4 * F = 1) : F * (c * (m * t) ^ 3) = c * m ^ 4 := by
  have : F * (c * (m * t) ^ 4) = c * m ^ 4 * (t ^ 4 * F) := by ring
  rw [this, h, mul_one]

theorem gap_ratio (lo hi : ℝ) (hh : 0 < hi) (hl : lo < hi) : 1 < lo / hi := by
  rw [one_lt_div hh]; exact hl
