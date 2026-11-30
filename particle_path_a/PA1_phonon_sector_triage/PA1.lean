-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/-
PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

PA1 algebra certificate (particle_path_a/PA1_phonon_sector_triage). It certifies only algebraic steps the lane uses:
not the physics, and no number, label or word of the lane beyond the stated inequalities on the frozen line values.
  p_inv:        K_sf P = a y/(a + y) inverts y = a p/(a - p) (the P equation of candidate C).
  flux_id:      y - a y/(a + y) = y^2/(a + y) (the theta equation's flux).
  force_law:    y^2/(a + y) = eps g/beta  ->  (beta y)^2/(eps beta a + eps beta y) = g  (a_ph^2/(a0 + eps5 a_ph) = g_N, a0 = eps5 beta a).
  E_convex:     y (y + 2a)/(K (a + y)^2) > 0 for y > 0, and its numerator identity.
  knee_*:       at g_N = a0 and eps5 = 0 the candidate gives 2 a0; the law's g/a0 = golden ratio phi, phi^2 = 1 + phi, phi < 2.
  div_*:        the vacuum divergence (2 f + r f')/r of f = c/r is c/r^2 > 0 and of f = c/r^2 is 0.
  hedgehog:     beta K_sf (K_sf beta M/(8 pi gamma)), gamma = K L^2/2, equals (K_sf beta^2/K)(K_sf/K)(K M/(4 pi L^2)).
  iso_*:        the rescaling theta = (eps/beta) t, P = beta P', K_sf = eps K/beta^2 multiplies the Newton-like and P.D theta terms by eps.
  gamma_eff_*:  (1 + gamma)(1 + eps) = 2 gives gamma - 1 = -2 eps/(1 + eps); eps <= 1.15e-5 gives |gamma - 1| <= 2.3e-5.
  eta_*:        Delta b eps at Delta b = 8.19e-4: <= 1e-15 at eps = 1.221e-12, > 1e-15 at the Cassini edge 1.15e-5.
  adiabatic_*:  (n/a^3)^2/(T/a^2)^3 = n^2/T^3 (n lambda^3 squared is constant in NR adiabatic expansion).
  lens_lt_one:  (gN + gs)/(gN + gs + s) < 1 for s > 0.
  KA4:          (1/2) c sqrt(G (4 a0^2/(G c^2))) = a0.
  MT1a_concave: -a^2/(K (a + y)^2) < 0 (the twin without the Newton-like term is gradient unstable).
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

theorem p_inv (a y : ℝ) (ha : 0 < a) (hy : 0 ≤ y) :
    a * (a * y / (a + y)) / (a - a * y / (a + y)) = y := by
  have h1 : a + y ≠ 0 := by positivity
  have h2 : a - a * y / (a + y) = a ^ 2 / (a + y) := by field_simp; ring
  rw [h2]
  have h3 : a ^ 2 ≠ 0 := by positivity
  field_simp

theorem flux_id (a y : ℝ) (ha : 0 < a) (hy : 0 ≤ y) :
    y - a * y / (a + y) = y ^ 2 / (a + y) := by
  have h1 : a + y ≠ 0 := by positivity
  field_simp; ring

theorem force_law (a β ε g y : ℝ) (ha : 0 < a) (hb : 0 < β) (he : 0 < ε) (hy : 0 ≤ y)
    (h : y ^ 2 / (a + y) = ε * g / β) :
    (β * y) ^ 2 / (ε * β * a + ε * (β * y)) = g := by
  have hay : 0 < a + y := by positivity
  have h' : y ^ 2 = ε * g / β * (a + y) := by
    rw [div_eq_iff (ne_of_gt hay)] at h; linarith
  have hden : ε * β * a + ε * (β * y) = ε * β * (a + y) := by ring
  rw [hden, div_eq_iff (by positivity), show (β * y) ^ 2 = β ^ 2 * y ^ 2 by ring, h']
  field_simp

theorem E_convex_num (a y : ℝ) : 2 * y * (a + y) - y ^ 2 = y * (y + 2 * a) := by ring

theorem E_convex (a y K : ℝ) (ha : 0 < a) (hy : 0 < y) (hK : 0 < K) :
    0 < y * (y + 2 * a) / (K * (a + y) ^ 2) := by positivity

theorem knee_candidate (a0 : ℝ) (h : 0 < a0) : a0 + Real.sqrt (a0 * a0) = 2 * a0 := by
  rw [Real.sqrt_mul_self (le_of_lt h)]; ring

theorem knee_law_phi : ((1 + Real.sqrt 5) / 2) ^ 2 = 1 + (1 + Real.sqrt 5) / 2 := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith [h5]

theorem knee_phi_lt_two : (1 + Real.sqrt 5) / 2 < 2 := by
  have : Real.sqrt 5 < 3 := by
    rw [show (3:ℝ) = Real.sqrt 9 by rw [show (9:ℝ) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  linarith

theorem div_one_over_r (c r : ℝ) (hr : 0 < r) : (2 * (c / r) + r * (-c / r ^ 2)) / r = c / r ^ 2 := by
  field_simp; ring

theorem div_one_over_r2 (c r : ℝ) (hr : 0 < r) : (2 * (c / r ^ 2) + r * (-2 * c / r ^ 3)) / r = 0 := by
  field_simp; ring

theorem hedgehog (Ks β M K L : ℝ) (hK : 0 < K) (hL : 0 < L) :
    β * Ks * (Ks * β * M / (8 * Real.pi * (K * L ^ 2 / 2)))
      = (Ks * β ^ 2 / K) * (Ks / K) * (K * M / (4 * Real.pi * L ^ 2)) := by
  have hp : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp; ring

theorem iso_newton (ε β K t : ℝ) (he : 0 < ε) (hb : 0 < β) (hK : 0 < K) :
    -((ε / β * t) ^ 2) / (2 * (ε * K / β ^ 2)) = ε * (-(t ^ 2) / (2 * K)) := by
  field_simp

theorem iso_PDtheta (ε β P t : ℝ) (hb : 0 < β) : (β * P) * (ε / β * t) = ε * (P * t) := by
  field_simp

theorem gamma_eff_id (ε : ℝ) (he : 0 ≤ ε) : (1 - ε) / (1 + ε) - 1 = -2 * ε / (1 + ε) := by
  have : 1 + ε ≠ 0 := by positivity
  field_simp; ring

theorem gamma_eff_solves (ε : ℝ) (he : 0 ≤ ε) : (1 + (1 - ε) / (1 + ε)) * (1 + ε) = 2 := by
  have : 1 + ε ≠ 0 := by positivity
  field_simp; ring

theorem gamma_eff_bound (ε : ℝ) (he : 0 ≤ ε) (hb : ε ≤ 1.15e-5) : 2 * ε / (1 + ε) ≤ 2.3e-5 := by
  rw [div_le_iff₀ (by positivity)]; nlinarith

theorem eta_at_microscope_edge : (8.19e-4 : ℝ) * 1.221e-12 ≤ 1e-15 := by norm_num

theorem eta_at_cassini_edge : (1e-15 : ℝ) < 8.19e-4 * 1.15e-5 := by norm_num

theorem adiabatic_sq (n T a : ℝ) (hT : 0 < T) (ha : 0 < a) :
    (n / a ^ 3) ^ 2 / (T / a ^ 2) ^ 3 = n ^ 2 / T ^ 3 := by
  field_simp

theorem lens_lt_one (gN gs s : ℝ) (h0 : 0 < gN + gs) (hs : 0 < s) : (gN + gs) / (gN + gs + s) < 1 := by
  rw [div_lt_one (by linarith)]; linarith

theorem KA4 (a0 c G : ℝ) (ha : 0 < a0) (hc : 0 < c) (hG : 0 < G) :
    (1 / 2) * c * Real.sqrt (G * (4 * a0 ^ 2 / (G * c ^ 2))) = a0 := by
  have h : G * (4 * a0 ^ 2 / (G * c ^ 2)) = (2 * a0 / c) ^ 2 := by field_simp; ring
  rw [h, Real.sqrt_sq (by positivity)]
  field_simp

theorem MT1a_concave (a y K : ℝ) (ha : 0 < a) (hy : 0 ≤ y) (hK : 0 < K) :
    -(a ^ 2) / (K * (a + y) ^ 2) < 0 := by
  have : 0 < a ^ 2 / (K * (a + y) ^ 2) := by positivity
  rw [neg_div]; linarith
