import Mathlib
/-! # MGE1: a medium on the edge of collapse. What is proved (kappa is NOT derived here)
1. `partition`, `mean_height`: heights with weight `exp(-r z)` have sum `1/r` and first moment `1/r^2`, so mean height `1/r`.
2. `energy_slope`: the energy `x^2 - 2 L (x - log(1+x))` has slope `2 x mu` with `mu = 1 - L/(1+x)`.
3. `edge_is_formB`: at `L = 1` the field equation in spherical symmetry is `g^2 = b (g + a)`.
4. `edge_number`, `kappa_formula`: at `L = 1`, `a = s sqrt(4 pi G m)` and `kappa = sqrt(4 pi) (s/c) sqrt(m/rho)`.
5. `settling`, `fast_is_dense`, `fast_is_slow_moving`: the settling time `s/a` is `1/sqrt(4 pi G m)`; settling within `t` needs density at least `1/(4 pi G t^2)` and speed at most `a t`.
6. `any_kappa`: at one density every positive kappa is reached by some speed `s`, and the settling time does not change.
7. `squeeze_heat`: squeezing or heating raises `L`. `beyond_edge`: for `L > 1` weak pulls have `mu < 0`. `short_of_edge`: for `L = 1 - e` the coefficient is `1 + e/x` times the law's.
8. `halo_never_opens`: in a flat-curve halo of the medium the pull is `sqrt 2` times the medium's own scale at every radius.
The medium itself (heights, constant force, one direction) and `L = 1` are premises. -/
open Real Set MeasureTheory
namespace MGE1

theorem partition {r : ℝ} (hr : 0 < r) : ∫ z in Ioi (0:ℝ), exp (-(r * z)) = 1 / r := by
  have h := integral_rpow_mul_exp_neg_mul_Ioi (a := 1) one_pos hr
  simpa using h

theorem mean_height {r : ℝ} (hr : 0 < r) : ∫ z in Ioi (0:ℝ), z * exp (-(r * z)) = 1 / r ^ 2 := by
  have h := integral_rpow_mul_exp_neg_mul_Ioi (a := 2) two_pos hr
  have e : ∀ z : ℝ, z ^ ((2:ℝ) - 1) = z := fun z => by norm_num
  simp only [e] at h
  rw [h, Gamma_two, mul_one, rpow_two, one_div_pow]

theorem energy_slope {L x : ℝ} (hx : -1 < x) :
    HasDerivAt (fun x => x ^ 2 - 2 * L * (x - log (1 + x))) (2 * x * (1 - L / (1 + x))) x := by
  have p : (1 + x) ≠ 0 := by linarith
  have h1 : HasDerivAt (fun x : ℝ => 1 + x) 1 x := by simpa using (hasDerivAt_id x).const_add 1
  have h2 := ((hasDerivAt_id x).sub (h1.log p)).const_mul (2 * L)
  have h3 := (hasDerivAt_pow 2 x).sub h2
  refine h3.congr_deriv ?_
  field_simp; ring

theorem edge_is_formB {g a b : ℝ} (hg : 0 < g) (ha : 0 < a) (h : (1 - 1 / (1 + g / a)) * g = b) : g ^ 2 = b * (g + a) := by
  have p : a + g ≠ 0 := by positivity
  have p2 : 1 + g / a ≠ 0 := by positivity
  rw [← h]; field_simp; ring

theorem edge_number {G m s a : ℝ} (hG : 0 < G) (hm : 0 < m) (hs : 0 < s) (ha : 0 < a) (h : 4 * π * G * m * s ^ 2 / a ^ 2 = 1) :
    a = s * sqrt (4 * π * G * m) := by
  have k : 0 < 4 * π * G * m := by positivity
  have e : a ^ 2 = (s * sqrt (4 * π * G * m)) ^ 2 := by
    rw [mul_pow, sq_sqrt k.le]; rw [div_eq_one_iff_eq (by positivity)] at h; linarith
  exact (pow_left_inj₀ ha.le (by positivity) two_ne_zero).1 e

theorem kappa_formula {G m s c ρ : ℝ} (hG : 0 < G) (hm : 0 < m) (hc : 0 < c) (hρ : 0 < ρ) :
    s * sqrt (4 * π * G * m) / (c * sqrt (G * ρ)) = sqrt (4 * π) * (s / c) * sqrt (m / ρ) := by
  have e : 4 * π * G * m = (4 * π) * (m / ρ) * (G * ρ) := by field_simp
  have q : sqrt (G * ρ) ≠ 0 := by positivity
  rw [e, sqrt_mul (by positivity), sqrt_mul (by positivity)]; field_simp

theorem settling {G m s : ℝ} (hs : 0 < s) : s / (s * sqrt (4 * π * G * m)) = 1 / sqrt (4 * π * G * m) := by
  field_simp

theorem fast_is_dense {G m t : ℝ} (hG : 0 < G) (hm : 0 < m) (ht : 0 < t) (h : 1 / sqrt (4 * π * G * m) ≤ t) : 1 / (4 * π * G * t ^ 2) ≤ m := by
  have k : 0 < 4 * π * G * m := by positivity
  have q := sqrt_pos.2 k
  rw [div_le_iff₀ q] at h
  have h2 : 1 ≤ t ^ 2 * (4 * π * G * m) := by
    have := pow_le_pow_left₀ zero_le_one h 2
    rwa [mul_pow, sq_sqrt k.le, one_pow] at this
  rw [div_le_iff₀ (by positivity)]; linarith

theorem fast_is_slow_moving {s a t : ℝ} (ha : 0 < a) (h : s / a ≤ t) : s ≤ a * t := by
  rw [div_le_iff₀ ha] at h; linarith

theorem any_kappa {G m c ρ : ℝ} (hG : 0 < G) (hm : 0 < m) (hc : 0 < c) (hρ : 0 < ρ) (k : ℝ) (hk : 0 < k) :
    ∃ s, 0 < s ∧ s * sqrt (4 * π * G * m) / (c * sqrt (G * ρ)) = k ∧ s / (s * sqrt (4 * π * G * m)) = 1 / sqrt (4 * π * G * m) := by
  have q : 0 < sqrt (4 * π * G * m) := by positivity
  have q2 : 0 < sqrt (G * ρ) := by positivity
  refine ⟨k * (c * sqrt (G * ρ)) / sqrt (4 * π * G * m), by positivity, by field_simp, settling (by positivity)⟩

theorem squeeze_heat {G a n T n' T' : ℝ} (hG : 0 < G) (ha : 0 < a) (hn : 0 < n) (hT : 0 < T) (h1 : n ≤ n') (h2 : T ≤ T') (h : n < n' ∨ T < T') :
    4 * π * G * (n * T) / a ^ 2 < 4 * π * G * (n' * T') / a ^ 2 := by
  have e : n * T < n' * T' := by
    rcases h with h | h
    · exact mul_lt_mul h h2 hT (by linarith)
    · exact mul_lt_mul' h1 h hT.le (by linarith)
  have k : 0 < 4 * π * G := by positivity
  exact div_lt_div_of_pos_right (mul_lt_mul_of_pos_left e k) (by positivity)

theorem beyond_edge {L x : ℝ} (hx : 0 ≤ x) (h : x < L - 1) : 1 - L / (1 + x) < 0 := by
  have : 1 < L / (1 + x) := by rw [lt_div_iff₀ (by linarith)]; linarith
  linarith

theorem short_of_edge {e x : ℝ} (hx : 0 < x) : 1 - (1 - e) / (1 + x) = (1 + e / x) * (1 - 1 / (1 + x)) := by
  have p : 1 + x ≠ 0 := by positivity
  field_simp; ring

theorem halo_never_opens {G s r : ℝ} (hG : 0 < G) (hs : 0 < s) (hr : 0 < r) :
    (2 * s ^ 2 / r) / (s * sqrt (4 * π * G * (s ^ 2 / (2 * π * G * r ^ 2)))) = sqrt 2 := by
  have e : 4 * π * G * (s ^ 2 / (2 * π * G * r ^ 2)) = 2 * (s / r) ^ 2 := by field_simp; ring
  have q : sqrt 2 ≠ 0 := by positivity
  rw [e, sqrt_mul (by norm_num), sqrt_sq (by positivity)]
  field_simp; rw [sq_sqrt (by norm_num)]

end MGE1
#print axioms MGE1.partition
#print axioms MGE1.mean_height
#print axioms MGE1.energy_slope
#print axioms MGE1.edge_is_formB
#print axioms MGE1.edge_number
#print axioms MGE1.kappa_formula
#print axioms MGE1.settling
#print axioms MGE1.fast_is_dense
#print axioms MGE1.fast_is_slow_moving
#print axioms MGE1.any_kappa
#print axioms MGE1.squeeze_heat
#print axioms MGE1.beyond_edge
#print axioms MGE1.short_of_edge
#print axioms MGE1.halo_never_opens
