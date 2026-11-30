-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/-
PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

PA1 MUTATE twin: a false variant of each theorem of PA1.lean, proved with the same tactics. This file MUST fail to
compile, with an error inside every theorem. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

-- p_inv with a + y replaced by a - y in the root
theorem p_inv_M (a y : ℝ) (ha : 0 < a) (hy : 0 ≤ y) :
    a * (a * y / (a + y)) / (a - a * y / (a + y)) = 2 * y := by
  have h1 : a + y ≠ 0 := by positivity
  have h2 : a - a * y / (a + y) = a ^ 2 / (a + y) := by field_simp; ring
  rw [h2]
  have h3 : a ^ 2 ≠ 0 := by positivity
  field_simp

theorem flux_id_M (a y : ℝ) (ha : 0 < a) (hy : 0 ≤ y) :
    y - a * y / (a + y) = y ^ 2 / (a - y) := by
  have h1 : a + y ≠ 0 := by positivity
  field_simp; ring

-- the force law with eps5 dropped from the a0 term (a0 = beta a)
theorem force_law_M (a β ε g y : ℝ) (ha : 0 < a) (hb : 0 < β) (he : 0 < ε) (hy : 0 ≤ y)
    (h : y ^ 2 / (a + y) = ε * g / β) :
    (β * y) ^ 2 / (β * a + ε * (β * y)) = g := by
  have hay : 0 < a + y := by positivity
  have h' : y ^ 2 = ε * g / β * (a + y) := by
    rw [div_eq_iff (ne_of_gt hay)] at h; linarith
  rw [div_eq_iff (by positivity), show (β * y) ^ 2 = β ^ 2 * y ^ 2 by ring, h']
  field_simp

theorem E_convex_num_M (a y : ℝ) : 2 * y * (a + y) - y ^ 2 = y * (y - 2 * a) := by ring

-- E'' of the twin without the Newton-like term claimed positive
theorem E_convex_M (a y K : ℝ) (ha : 0 < a) (hy : 0 < y) (hK : 0 < K) :
    0 < -(a ^ 2) / (K * (a + y) ^ 2) := by positivity

theorem knee_candidate_M (a0 : ℝ) (h : 0 < a0) : a0 + Real.sqrt (a0 * a0) = (1 + Real.sqrt 5) / 2 * a0 := by
  rw [Real.sqrt_mul_self (le_of_lt h)]; ring

theorem knee_law_phi_M : ((1 + Real.sqrt 5) / 2) ^ 2 = 2 + (1 + Real.sqrt 5) / 2 := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith [h5]

theorem knee_phi_lt_two_M : 2 < (1 + Real.sqrt 5) / 2 := by
  have : Real.sqrt 5 < 3 := by
    rw [show (3:ℝ) = Real.sqrt 9 by rw [show (9:ℝ) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  linarith

-- the cubic dual's P ~ 1/r^2 claimed to have a positive divergence c/r^3
theorem div_one_over_r2_M (c r : ℝ) (hr : 0 < r) : (2 * (c / r ^ 2) + r * (-2 * c / r ^ 3)) / r = c / r ^ 3 := by
  field_simp; ring

theorem div_one_over_r_M (c r : ℝ) (hr : 0 < r) : (2 * (c / r) + r * (-c / r ^ 2)) / r = 0 := by
  field_simp; ring

theorem hedgehog_M (Ks β M K L : ℝ) (hK : 0 < K) (hL : 0 < L) :
    β * Ks * (Ks * β * M / (8 * Real.pi * (K * L ^ 2 / 2)))
      = (Ks * β ^ 2 / K) * (K * M / (4 * Real.pi * L ^ 2)) := by
  have hp : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp; ring

theorem iso_newton_M (ε β K t : ℝ) (he : 0 < ε) (hb : 0 < β) (hK : 0 < K) :
    -((ε / β * t) ^ 2) / (2 * (ε * K / β ^ 2)) = ε ^ 2 * (-(t ^ 2) / (2 * K)) := by
  field_simp

theorem iso_PDtheta_M (ε β P t : ℝ) (hb : 0 < β) : (β * P) * (ε / β * t) = ε * β * (P * t) := by
  field_simp

-- gamma - 1 with the factor 2 dropped
theorem gamma_eff_id_M (ε : ℝ) (he : 0 ≤ ε) : (1 - ε) / (1 + ε) - 1 = -ε / (1 + ε) := by
  have : 1 + ε ≠ 0 := by positivity
  field_simp; ring

theorem gamma_eff_solves_M (ε : ℝ) (he : 0 ≤ ε) : (1 + (1 - ε) / (1 + ε)) * (1 + ε) = 2 + ε := by
  have : 1 + ε ≠ 0 := by positivity
  field_simp; ring

theorem gamma_eff_bound_M (ε : ℝ) (he : 0 ≤ ε) (hb : ε ≤ 1.15e-5) : 2 * ε / (1 + ε) ≤ 1.0e-5 := by
  rw [div_le_iff₀ (by positivity)]; nlinarith

theorem eta_at_microscope_edge_M : (8.19e-4 : ℝ) * 1.3e-12 ≤ 1e-15 := by norm_num

theorem eta_at_cassini_edge_M : (8.19e-4 : ℝ) * 1.15e-5 ≤ 1e-15 := by norm_num

-- MT3: T ~ a^-1 claimed adiabatic-invariant
theorem adiabatic_sq_M (n T a : ℝ) (hT : 0 < T) (ha : 0 < a) :
    (n / a ^ 3) ^ 2 / (T / a) ^ 3 = n ^ 2 / T ^ 3 := by
  field_simp

theorem lens_lt_one_M (gN gs s : ℝ) (h0 : 0 < gN + gs) (hs : 0 < s) : 1 < (gN + gs) / (gN + gs + s) := by
  rw [div_lt_one (by linarith)]; linarith

-- MT4: kappa = 1
theorem KA4_M (a0 c G : ℝ) (ha : 0 < a0) (hc : 0 < c) (hG : 0 < G) :
    c * Real.sqrt (G * (4 * a0 ^ 2 / (G * c ^ 2))) = a0 := by
  have h : G * (4 * a0 ^ 2 / (G * c ^ 2)) = (2 * a0 / c) ^ 2 := by field_simp; ring
  rw [h, Real.sqrt_sq (by positivity)]
  field_simp

theorem MT1a_concave_M (a y K : ℝ) (ha : 0 < a) (hy : 0 ≤ y) (hK : 0 < K) :
    0 < -(a ^ 2) / (K * (a + y) ^ 2) := by
  have : 0 < a ^ 2 / (K * (a + y) ^ 2) := by positivity
  rw [neg_div]; linarith
