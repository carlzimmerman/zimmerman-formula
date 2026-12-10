import Mathlib

/-!
# LSM1 — what could set the screen length L*? (closure_2026_12_10/LSM1_screen_length_mechanism)

The algebra behind the lane's words, over Mathlib's reals. Lengths in pc, mu_K in 1/Mpc (1 Mpc = 10^6 pc), so the
tie L* = 1/mu_K reads L = 10^6 / mu.

* `bbn_below_window`: mu_K >= 8.89e6 /Mpc (the record's BBN line) gives 1/mu_K < 21.8 pc, below the G6 floor (M1).
* `galaxy_above_window`: 0 < mu_K <= 7.08 /Mpc (the record's SPARC line) gives 1/mu_K > 270.5 pc, above LMAX (M1).
* `tie_coefficient_gap`: a tie mu_K L* = c_mu (c_mu = mu L / 10^6) with both record sides and the window needs
  c_mu >= 193 (BBN side) and c_mu <= 0.00028 (KiDS host-free side, mu_K <= 1.00 /Mpc): impossible (M1).
* `gammaPi_cap_iff`: at the cap the stiffness term's nonlinear size is gamma_L Pi = L^2 a/(c^2 r); it is <= eps iff
  r >= L^2 a/(c^2 eps): a length with no mass in it (M2).
* `lam_par_antitone`, `lam_perp_antitone`: the action's cloud L/sqrt(2x(x+2)) and L/sqrt(2x) shrink as the local field
  x grows (M2).
* `jeans_antitone`: c_s sqrt(pi/(G rho)) is strictly decreasing in rho: a lower-density system gets the longer
  screen (M3, the sign of the zinger).
* `rhobar_antitone`: at fixed acceleration g the enclosed mean density 3g/(4 pi G r) falls with size: "smaller than
  L*" and "denser than 3 g/(4 pi G L*)" are the same statement at fixed g (M3).
* `hubble_number_tiny`: 25 pc over c^2/a0 (3.112e10 pc canonical, 2.575e10 alt) is below 1e-9 (M4).
-/

namespace LSM1

theorem bbn_below_window (mu : ℝ) (h : 8.89e6 ≤ mu) : 1e6 / mu < 21.8 := by
  have hpos : (0 : ℝ) < mu := by linarith
  rw [div_lt_iff₀ hpos]; nlinarith

theorem galaxy_above_window (mu : ℝ) (h0 : 0 < mu) (h : mu ≤ 7.08) : 270.5 < 1e6 / mu := by
  rw [lt_div_iff₀ h0]; nlinarith

theorem tie_coefficient_gap (mu1 mu2 L1 L2 : ℝ) (h1 : 8.89e6 ≤ mu1) (hL1 : 21.8 ≤ L1)
    (h2 : 0 < mu2) (h2' : mu2 ≤ 1.00) (hL2 : 0 < L2) (hL2' : L2 ≤ 270.5) :
    193 ≤ mu1 * L1 / 1e6 ∧ mu2 * L2 / 1e6 ≤ 0.00028 := by
  constructor
  · rw [le_div_iff₀ (by norm_num)]; nlinarith
  · rw [div_le_iff₀ (by norm_num)]; nlinarith

theorem gammaPi_cap_iff (L a c r eps : ℝ) (_hL : 0 < L) (_ha : 0 < a) (hc : 0 < c) (hr : 0 < r) (he : 0 < eps) :
    L ^ 2 * a / (c ^ 2 * r) ≤ eps ↔ L ^ 2 * a / (c ^ 2 * eps) ≤ r := by
  have hc2 : 0 < c ^ 2 := by positivity
  rw [div_le_iff₀ (by positivity), div_le_iff₀ (by positivity)]
  constructor <;> intro h <;> nlinarith [mul_pos hc2 hr, mul_pos hc2 he]

theorem lam_par_antitone (L x1 x2 : ℝ) (hL : 0 < L) (h1 : 0 < x1) (h12 : x1 < x2) :
    L / Real.sqrt (2 * x2 * (x2 + 2)) < L / Real.sqrt (2 * x1 * (x1 + 2)) := by
  have hx2 : 0 < x2 := by linarith
  apply div_lt_div_of_pos_left hL (Real.sqrt_pos.mpr (by positivity))
  apply Real.sqrt_lt_sqrt (by positivity); nlinarith

theorem lam_perp_antitone (L x1 x2 : ℝ) (hL : 0 < L) (h1 : 0 < x1) (h12 : x1 < x2) :
    L / Real.sqrt (2 * x2) < L / Real.sqrt (2 * x1) := by
  apply div_lt_div_of_pos_left hL (Real.sqrt_pos.mpr (by positivity))
  apply Real.sqrt_lt_sqrt (by positivity); linarith

theorem jeans_antitone (cs G r1 r2 : ℝ) (hc : 0 < cs) (hG : 0 < G) (h1 : 0 < r1) (h12 : r1 < r2) :
    cs * Real.sqrt (Real.pi / (G * r2)) < cs * Real.sqrt (Real.pi / (G * r1)) := by
  have hr2 : 0 < r2 := by linarith
  apply mul_lt_mul_of_pos_left _ hc
  apply Real.sqrt_lt_sqrt (by positivity)
  apply div_lt_div_of_pos_left Real.pi_pos (by positivity)
  nlinarith

theorem rhobar_antitone (g G r1 r2 : ℝ) (hg : 0 < g) (hG : 0 < G) (h1 : 0 < r1) (h12 : r1 < r2) :
    3 * g / (4 * Real.pi * G * r2) < 3 * g / (4 * Real.pi * G * r1) := by
  have hr2 : 0 < r2 := by linarith
  apply div_lt_div_of_pos_left (by positivity) (by positivity)
  have : 0 < 4 * Real.pi * G := by positivity
  nlinarith

theorem hubble_number_tiny : (25 : ℝ) / 3.112e10 < 1e-9 ∧ (25 : ℝ) / 2.575e10 < 1e-9 := by
  constructor <;> norm_num

end LSM1
