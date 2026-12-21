import Mathlib

/-!
SHO15: the unit chain of kappa = a0 / (c sqrt(G rho)) and its scaling with H0. Lean certifies that the conclusions follow from the
definitions; no measured a0 is certified, and nothing here derives kappa = 1/2 (FITTED).
-/

open Real

namespace SHO15

/-- critical density -/
noncomputable def rhoc (G H : ℝ) : ℝ := 3 * H ^ 2 / (8 * π * G)
/-- c sqrt(G rho), rho = Om * critical density (Om = Omega_L: canonical footing; Om = 1: alt footing) -/
noncomputable def unit (c G H Om : ℝ) : ℝ := c * √(G * (Om * rhoc G H))
noncomputable def kappa (a0 c G H Om : ℝ) : ℝ := a0 / unit c G H Om

/-- G drops out: c sqrt(G rho) = c H sqrt(3 Om/(8 pi)). -/
theorem unit_closed (c G H Om : ℝ) (hG : 0 < G) (hH : 0 < H) :
    unit c G H Om = c * H * √(3 * Om / (8 * π)) := by
  have h : G * (Om * rhoc G H) = H ^ 2 * (3 * Om / (8 * π)) := by
    unfold rhoc; field_simp
  unfold unit
  rw [h, sqrt_mul (sq_nonneg H), sqrt_sq hH.le, mul_assoc]

/-- The two footings differ by the factor sqrt(Omega_L). -/
theorem footings (a0 c G H Om : ℝ) (hG : 0 < G) (hH : 0 < H) (hO : 0 < Om) :
    kappa a0 c G H 1 = √Om * kappa a0 c G H Om := by
  have e : √(3 * Om / (8 * π)) = √Om * √(3 * 1 / (8 * π)) := by
    rw [← sqrt_mul hO.le]; congr 1; ring
  have h1 : √Om ≠ 0 := (sqrt_pos.mpr hO).ne'
  unfold kappa
  rw [unit_closed c G H 1 hG hH, unit_closed c G H Om hG hH, e]
  field_simp

/-- Fixed a0 (ladder distances do not know H0): kappa goes as 1/H0. -/
theorem ladder (a0 c G H Om t : ℝ) (hG : 0 < G) (hH : 0 < H) (ht : 0 < t) :
    kappa a0 c G (t * H) Om = t⁻¹ * kappa a0 c G H Om := by
  unfold kappa
  rw [unit_closed c G _ Om hG (mul_pos ht hH), unit_closed c G H Om hG hH]
  rw [show c * (t * H) * √(3 * Om / (8 * π)) = t * (c * H * √(3 * Om / (8 * π))) by ring, div_eq_mul_inv, mul_inv,
    div_eq_mul_inv]
  ring

/-- Deep limit: with g = V^2/(theta D) and a baryonic pull free of D, a0 = g^2/gN goes as 1/D^2. -/
theorem deep_distance (V θ D gN : ℝ) :
    (V ^ 2 / (θ * D)) ^ 2 / gN = V ^ 4 / (θ ^ 2 * gN) / D ^ 2 := by
  simp only [div_pow, mul_pow, div_div]; ring_nf

/-- Flow distances D = v/H0 and a0 = A/D^2: kappa goes as H0^(+1). -/
theorem flow (A v c G H Om t : ℝ) (hG : 0 < G) (hH : 0 < H) (ht : 0 < t) :
    kappa (A / (v / (t * H)) ^ 2) c G (t * H) Om = t * kappa (A / (v / H) ^ 2) c G H Om := by
  have e : A / (v / (t * H)) ^ 2 = t ^ 2 * (A / (v / H) ^ 2) := by
    simp only [div_pow, mul_pow, div_div_eq_mul_div]; ring
  rw [ladder _ c G H Om t hG hH ht, e]
  unfold kappa
  field_simp

/-- General power: if a0 goes as H0^q (q = 2 for flow distances in the deep limit, q = 0 for ladder), kappa goes as H0^(q-1). -/
theorem mixed (A c G H Om t q : ℝ) (hG : 0 < G) (hH : 0 < H) (ht : 0 < t) :
    kappa (A * (t * H) ^ q) c G (t * H) Om = t ^ (q - 1) * kappa (A * H ^ q) c G H Om := by
  rw [ladder _ c G H Om t hG hH ht, mul_rpow ht.le hH.le, rpow_sub ht, rpow_one]
  unfold kappa
  field_simp

/-- The adopted law mu = x/(1+x) solved for a0: a0 = g^2/gN - g. -/
theorem law_inverse (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) :
    g ^ 2 / (g * ((g / a0) / (1 + g / a0))) - g = a0 := by
  have : a0 + g ≠ 0 := by positivity
  field_simp
  ring

/-- H0 = 67.4 km/s/Mpc in 1/s -/
noncomputable def H674 : ℝ := 67400 / 30856775814913673000000

theorem canonical_value (G : ℝ) (hG : 0 < G) :
    1.8720e-10 < unit 299792458 G H674 0.6847 ∧ unit 299792458 G H674 0.6847 < 1.8721e-10 := by
  have hH : 0 < H674 := by unfold H674; norm_num
  rw [unit_closed _ _ _ _ hG hH]
  have p1 := pi_gt_d6; have p2 := pi_lt_d6
  have a : (0.285875 : ℝ) < √(3 * 0.6847 / (8 * π)) := by
    apply lt_sqrt_of_sq_lt; rw [lt_div_iff₀ (by positivity)]; nlinarith
  have b : √(3 * 0.6847 / (8 * π)) < 0.28589 := by
    rw [sqrt_lt' (by norm_num), div_lt_iff₀ (by positivity)]; nlinarith
  unfold H674
  constructor <;> nlinarith

theorem alt_value (G : ℝ) (hG : 0 < G) :
    2.2623e-10 < unit 299792458 G H674 1 ∧ unit 299792458 G H674 1 < 2.2625e-10 := by
  have hH : 0 < H674 := by unfold H674; norm_num
  rw [unit_closed _ _ _ _ hG hH]
  have p1 := pi_gt_d6; have p2 := pi_lt_d6
  have a : (0.345489 : ℝ) < √(3 * 1 / (8 * π)) := by
    apply lt_sqrt_of_sq_lt; rw [lt_div_iff₀ (by positivity)]; nlinarith
  have b : √(3 * 1 / (8 * π)) < 0.345496 := by
    rw [sqrt_lt' (by norm_num), div_lt_iff₀ (by positivity)]; nlinarith
  unfold H674
  constructor <;> nlinarith

/-! ### Altered copies: each must fail (wrong factor, sign or power) -/

theorem unit_closed_MUT (c G H Om : ℝ) (hG : 0 < G) (hH : 0 < H) :
    unit c G H Om = c * H * √(3 * Om / (4 * π)) := by
  have h : G * (Om * rhoc G H) = H ^ 2 * (3 * Om / (8 * π)) := by
    unfold rhoc; field_simp
  unfold unit
  rw [h, sqrt_mul (sq_nonneg H), sqrt_sq hH.le, mul_assoc]

theorem footings_MUT (a0 c G H Om : ℝ) (hG : 0 < G) (hH : 0 < H) (hO : 0 < Om) :
    kappa a0 c G H 1 = Om * kappa a0 c G H Om := by
  have e : √(3 * Om / (8 * π)) = √Om * √(3 * 1 / (8 * π)) := by
    rw [← sqrt_mul hO.le]; congr 1; ring
  have h1 : √Om ≠ 0 := (sqrt_pos.mpr hO).ne'
  unfold kappa
  rw [unit_closed c G H 1 hG hH, unit_closed c G H Om hG hH, e]
  field_simp

theorem ladder_MUT (a0 c G H Om t : ℝ) (hG : 0 < G) (hH : 0 < H) (ht : 0 < t) :
    kappa a0 c G (t * H) Om = t * kappa a0 c G H Om := by
  unfold kappa
  rw [unit_closed c G _ Om hG (mul_pos ht hH), unit_closed c G H Om hG hH]
  rw [show c * (t * H) * √(3 * Om / (8 * π)) = t * (c * H * √(3 * Om / (8 * π))) by ring, div_eq_mul_inv, mul_inv,
    div_eq_mul_inv]
  ring

theorem deep_distance_MUT (V θ D gN : ℝ) :
    (V ^ 2 / (θ * D)) ^ 2 / gN = V ^ 4 / (θ ^ 2 * gN) / D := by
  simp only [div_pow, mul_pow, div_div]; ring_nf

theorem flow_MUT (A v c G H Om t : ℝ) (hG : 0 < G) (hH : 0 < H) (ht : 0 < t) :
    kappa (A / (v / (t * H)) ^ 2) c G (t * H) Om = t⁻¹ * kappa (A / (v / H) ^ 2) c G H Om := by
  have e : A / (v / (t * H)) ^ 2 = t ^ 2 * (A / (v / H) ^ 2) := by
    simp only [div_pow, mul_pow, div_div_eq_mul_div]; ring
  rw [ladder _ c G H Om t hG hH ht, e]
  unfold kappa
  field_simp

theorem mixed_MUT (A c G H Om t q : ℝ) (hG : 0 < G) (hH : 0 < H) (ht : 0 < t) :
    kappa (A * (t * H) ^ q) c G (t * H) Om = t ^ (q - 2) * kappa (A * H ^ q) c G H Om := by
  rw [ladder _ c G H Om t hG hH ht, mul_rpow ht.le hH.le, rpow_sub ht, rpow_one]
  unfold kappa
  field_simp

theorem law_inverse_MUT (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) :
    g ^ 2 / (g * ((g / a0) / (1 + g / a0))) + g = a0 := by
  have : a0 + g ≠ 0 := by positivity
  field_simp
  ring

theorem canonical_value_MUT (G : ℝ) (hG : 0 < G) :
    1.8820e-10 < unit 299792458 G H674 0.6847 ∧ unit 299792458 G H674 0.6847 < 1.8721e-10 := by
  have hH : 0 < H674 := by unfold H674; norm_num
  rw [unit_closed _ _ _ _ hG hH]
  have p1 := pi_gt_d6; have p2 := pi_lt_d6
  have a : (0.285875 : ℝ) < √(3 * 0.6847 / (8 * π)) := by
    apply lt_sqrt_of_sq_lt; rw [lt_div_iff₀ (by positivity)]; nlinarith
  have b : √(3 * 0.6847 / (8 * π)) < 0.28589 := by
    rw [sqrt_lt' (by norm_num), div_lt_iff₀ (by positivity)]; nlinarith
  unfold H674
  constructor <;> nlinarith

theorem alt_value_MUT (G : ℝ) (hG : 0 < G) :
    2.3624e-10 < unit 299792458 G H674 1 ∧ unit 299792458 G H674 1 < 2.2625e-10 := by
  have hH : 0 < H674 := by unfold H674; norm_num
  rw [unit_closed _ _ _ _ hG hH]
  have p1 := pi_gt_d6; have p2 := pi_lt_d6
  have a : (0.345489 : ℝ) < √(3 * 1 / (8 * π)) := by
    apply lt_sqrt_of_sq_lt; rw [lt_div_iff₀ (by positivity)]; nlinarith
  have b : √(3 * 1 / (8 * π)) < 0.345496 := by
    rw [sqrt_lt' (by norm_num), div_lt_iff₀ (by positivity)]; nlinarith
  unfold H674
  constructor <;> nlinarith

end SHO15
