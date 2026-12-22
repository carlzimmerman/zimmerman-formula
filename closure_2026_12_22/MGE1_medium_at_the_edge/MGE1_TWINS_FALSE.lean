import Mathlib
/-! # MGE1, altered copies: each statement below is a changed copy of a theorem of `MGE1.lean`, and its negation is proved -/
open Real Set MeasureTheory
namespace MGE1F

/-- partition with `1/r^2` -/
theorem partition_F : ¬ ∀ r : ℝ, 0 < r → ∫ z in Ioi (0:ℝ), exp (-(r * z)) = 1 / r ^ 2 := by
  intro h; have h1 := h 2 two_pos
  have h2 := integral_rpow_mul_exp_neg_mul_Ioi (a := 1) one_pos (two_pos : (0:ℝ) < 2)
  norm_num at h1 h2; rw [h1] at h2; norm_num at h2

/-- mean height with `1/r` for the first moment -/
theorem mean_height_F : ¬ ∀ r : ℝ, 0 < r → ∫ z in Ioi (0:ℝ), z * exp (-(r * z)) = 1 / r := by
  intro h; have h1 := h 2 two_pos
  have h2 := integral_rpow_mul_exp_neg_mul_Ioi (a := 2) two_pos (two_pos : (0:ℝ) < 2)
  have e : ∀ z : ℝ, z ^ ((2:ℝ) - 1) = z := fun z => by norm_num
  simp only [e] at h2; rw [h1, Gamma_two, mul_one, rpow_two] at h2; norm_num at h2

/-- slope with `+ L/(1+x)` -/
theorem energy_slope_F : ¬ ∀ L x : ℝ, -1 < x → HasDerivAt (fun x => x ^ 2 - 2 * L * (x - log (1 + x))) (2 * x * (1 + L / (1 + x))) x := by
  intro h
  have h1 := h 1 1 (by norm_num)
  have a1 : HasDerivAt (fun x : ℝ => 1 + x) 1 1 := by simpa using (hasDerivAt_id (1:ℝ)).const_add 1
  have h2 := (hasDerivAt_pow 2 (1:ℝ)).sub (((hasDerivAt_id (1:ℝ)).sub (a1.log (by norm_num))).const_mul (2 * 1))
  have := h1.unique h2
  norm_num at this

/-- form B with `g - a` -/
theorem edge_is_formB_F : ¬ ∀ g a b : ℝ, 0 < g → 0 < a → (1 - 1 / (1 + g / a)) * g = b → g ^ 2 = b * (g - a) := by
  intro h; have := h 1 1 (1/2) one_pos one_pos (by norm_num); norm_num at this

/-- the number without the root's `4 pi` -/
theorem edge_number_F : ¬ ∀ G m s a : ℝ, 0 < G → 0 < m → 0 < s → 0 < a → 4 * π * G * m * s ^ 2 / a ^ 2 = 1 → a = s * sqrt (G * m) := by
  intro h
  have p := pi_gt_three
  have q : 0 < sqrt (4 * π) := by positivity
  have := h 1 1 1 (sqrt (4 * π)) one_pos one_pos one_pos q (by rw [sq_sqrt (by positivity)]; field_simp)
  rw [mul_one, sqrt_one, mul_one] at this
  have s2 : sqrt (4 * π) * sqrt (4 * π) = 4 * π := mul_self_sqrt (by positivity)
  rw [this] at s2; linarith

/-- kappa with `rho/m` in place of `m/rho` -/
theorem kappa_formula_F : ¬ ∀ G m s c ρ : ℝ, 0 < G → 0 < m → 0 < c → 0 < ρ → s * sqrt (4 * π * G * m) / (c * sqrt (G * ρ)) = sqrt (4 * π) * (s / c) * sqrt (ρ / m) := by
  intro h
  have := h 1 4 1 1 1 one_pos (by norm_num) one_pos one_pos
  have q : 0 < sqrt (4 * π) := by positivity
  have r4 : sqrt 4 = (2:ℝ) := by rw [show (4:ℝ) = 2 ^ 2 by norm_num, sqrt_sq (by norm_num)]
  have e1 : sqrt (4 * π * 1 * 4) = sqrt (4 * π) * 2 := by rw [mul_one, sqrt_mul (by positivity) 4, r4]
  have e2 : sqrt ((1:ℝ) / 4) = 1 / 2 := by rw [sqrt_div (by norm_num), r4, sqrt_one]
  have e3 : sqrt ((1:ℝ) * 1) = 1 := by rw [mul_one, sqrt_one]
  rw [e1, e2, e3] at this
  have t : sqrt (4 * π) * 2 = sqrt (4 * π) * (1 / 2) := by linarith
  linarith

/-- settling time `sqrt` instead of `1/sqrt` -/
theorem settling_F : ¬ ∀ G m s : ℝ, 0 < s → s / (s * sqrt (4 * π * G * m)) = sqrt (4 * π * G * m) := by
  intro h
  have p := pi_gt_three
  have h1 := h 1 1 1 one_pos
  rw [one_mul, mul_one, mul_one] at h1
  have q : 0 < sqrt (4 * π) := by positivity
  have s2 : sqrt (4 * π) * sqrt (4 * π) = 4 * π := mul_self_sqrt (by positivity)
  rw [div_eq_iff q.ne'] at h1
  linarith

/-- fast means dense, without `4 pi` -/
theorem fast_is_dense_F : ¬ ∀ G m t : ℝ, 0 < G → 0 < m → 0 < t → 1 / sqrt (4 * π * G * m) ≤ t → 1 / (G * t ^ 2) ≤ m := by
  intro h
  have p := pi_gt_three
  have q : 0 < sqrt (4 * π) := by positivity
  have := h 1 1 (1 / sqrt (4 * π)) one_pos one_pos (by positivity) (by simp)
  rw [one_mul, one_div_pow, one_div_one_div, sq_sqrt (by positivity)] at this
  linarith

/-- fast means quick pieces: the wrong way round -/
theorem fast_is_slow_moving_F : ¬ ∀ s a t : ℝ, 0 < a → s / a ≤ t → a * t ≤ s := by
  intro h; have := h 1 1 2 one_pos (by norm_num); norm_num at this

/-- one density, one kappa -/
theorem any_kappa_F : ¬ ∀ G m c ρ : ℝ, 0 < G → 0 < m → 0 < c → 0 < ρ → ∃ k, ∀ s, 0 < s → s * sqrt (4 * π * G * m) / (c * sqrt (G * ρ)) = k := by
  intro h
  obtain ⟨k, hk⟩ := h 1 1 1 1 one_pos one_pos one_pos one_pos
  have h1 := hk 1 one_pos; have h2 := hk 2 two_pos
  have q : 0 < sqrt (4 * π * 1 * 1) := by positivity
  have e3 : sqrt ((1:ℝ) * 1) = 1 := by rw [mul_one, sqrt_one]
  rw [e3] at h1 h2
  linarith

/-- squeezing lowers `L` -/
theorem squeeze_heat_F : ¬ ∀ G a n T n' T' : ℝ, 0 < G → 0 < a → 0 < n → 0 < T → n ≤ n' → T ≤ T' → (n < n' ∨ T < T') → 4 * π * G * (n' * T') / a ^ 2 < 4 * π * G * (n * T) / a ^ 2 := by
  intro h
  have := h 1 1 1 1 2 1 one_pos one_pos one_pos one_pos (by norm_num) le_rfl (Or.inl (by norm_num))
  have p := pi_pos
  norm_num at this; linarith

/-- beyond the edge weak pulls are still fine -/
theorem beyond_edge_F : ¬ ∀ L x : ℝ, 0 ≤ x → x < L - 1 → 0 ≤ 1 - L / (1 + x) := by
  intro h; have := h 3 1 (by norm_num) (by norm_num); norm_num at this

/-- short of the edge the error is `e` and not `e/x` -/
theorem short_of_edge_F : ¬ ∀ e x : ℝ, 0 < x → 1 - (1 - e) / (1 + x) = (1 + e) * (1 - 1 / (1 + x)) := by
  intro h; have := h 1 2 two_pos; norm_num at this

/-- the halo's pull equals the medium's scale -/
theorem halo_never_opens_F : ¬ ∀ G s r : ℝ, 0 < G → 0 < s → 0 < r → (2 * s ^ 2 / r) / (s * sqrt (4 * π * G * (s ^ 2 / (2 * π * G * r ^ 2)))) = 1 := by
  intro h
  have := h 1 1 1 one_pos one_pos one_pos
  have e : 4 * π * 1 * ((1:ℝ) ^ 2 / (2 * π * 1 * 1 ^ 2)) = 2 := by
    have := pi_ne_zero
    field_simp; ring
  rw [e] at this
  have q : 0 < sqrt 2 := by positivity
  rw [div_eq_one_iff_eq (by positivity)] at this
  have s2 : sqrt 2 * sqrt 2 = (2:ℝ) := mul_self_sqrt (by norm_num)
  norm_num at this
  nlinarith

/-- without the count from the undisturbed height -/
theorem free_energy_F : ¬ ∀ r x T : ℝ, 0 < r → 0 < 1 + x → -T * log ((∫ z in Ioi (0:ℝ), exp (-(r * (1 + x) * z))) / ∫ z in Ioi (0:ℝ), exp (-(r * z))) = -T * (x - log (1 + x)) := by
  intro h
  have h1 := h 1 1 1 one_pos (by norm_num)
  have pa : ∀ r : ℝ, 0 < r → ∫ z in Ioi (0:ℝ), exp (-(r * z)) = 1 / r := by
    intro r hr; have h := integral_rpow_mul_exp_neg_mul_Ioi (a := 1) one_pos hr; simpa using h
  rw [pa (1 * (1 + 1)) (by norm_num), pa 1 one_pos] at h1
  have e : (1:ℝ) / (1 * (1 + 1)) / (1 / 1) = 2⁻¹ := by norm_num
  have e2 : (1:ℝ) + 1 = 2 := by norm_num
  rw [e, log_inv, e2] at h1; linarith

/-- with `8 pi G` in `L` -/
theorem total_energy_F : ¬ ∀ G a n T x : ℝ, 0 < G → 0 < a → (a * x) ^ 2 / (8 * π * G) + n * (-T * (x - log (1 + x))) = a ^ 2 / (8 * π * G) * (x ^ 2 - 2 * (8 * π * G * (n * T) / a ^ 2) * (x - log (1 + x))) := by
  intro h
  have h1 := h 1 1 1 1 1 one_pos one_pos
  have p := pi_pos
  have l : log ((1:ℝ) + 1) < 1 := by
    have := log_lt_sub_one_of_pos (show (0:ℝ) < 1 + 1 by norm_num) (by norm_num); linarith
  have e : (1:ℝ) ^ 2 / (8 * π * 1) * (1 ^ 2 - 2 * (8 * π * 1 * (1 * 1) / 1 ^ 2) * (1 - log (1 + 1))) = (1 * 1) ^ 2 / (8 * π * 1) - 2 * (1 - log (1 + 1)) := by field_simp
  rw [e] at h1
  generalize log ((1:ℝ) + 1) = y at h1 l
  generalize ((1:ℝ) * 1) ^ 2 / (8 * π * 1) = w at h1
  linarith

/-- the least time without the 2 turned round -/
theorem least_time_F : ¬ ∀ G m n q g t : ℝ, 0 < G → 0 < m → 0 < n → 0 < q → 0 < g → g / (4 * π * G * q * n) ≤ q / m * g * t ^ 2 / 2 → 4 / ((q / m) ^ 2 * (4 * π * G * (m * n))) ≤ t ^ 2 := by
  intro h
  have p := pi_pos
  have s2 : sqrt (1 / (2 * π)) ^ 2 = 1 / (2 * π) := sq_sqrt (by positivity)
  have h1 := h 1 1 1 1 1 (sqrt (1 / (2 * π))) one_pos one_pos one_pos one_pos one_pos (by rw [s2]; apply le_of_eq; field_simp; norm_num)
  rw [s2] at h1
  rw [div_le_div_iff₀ (by positivity) (by positivity)] at h1
  nlinarith

theorem pressure_sets_scale_F : ¬ ∀ G n T f q : ℝ, 0 < f → 0 < q → 4 * π * G * (n * T) * q ^ 2 / f ^ 2 = 1 → (f / q) ^ 2 = 4 * π * G * (n * T) * q ^ 2 := by
  intro h
  have := h (1 / (4 * π)) 1 (1 / 4) 1 2 one_pos two_pos (by have := pi_pos; field_simp; try norm_num)
  have p := pi_pos
  field_simp at this; norm_num at this
theorem kappa_pressure_F : ¬ ∀ G P a c ρ : ℝ, 0 < G → 0 < c → 0 < ρ → a ^ 2 = 4 * π * G * P → (a / (c * sqrt (G * ρ))) ^ 2 = P / (ρ * c ^ 2) := by
  intro h
  have p := pi_gt_three
  have := h 1 1 (sqrt (4 * π)) 1 1 one_pos one_pos one_pos (by rw [sq_sqrt (by positivity)]; ring)
  rw [mul_one, sqrt_one, mul_one, div_one, sq_sqrt (by positivity)] at this
  norm_num at this; linarith
theorem half_needs_F : ¬ ∀ k w : ℝ, 0 < k → k ^ 2 = 4 * π * w → (k = 1 / 2 ↔ w = 1 / (4 * π)) := by
  intro h
  have p := pi_pos
  have := (h (1 / 2) (1 / (16 * π)) (by norm_num) (by field_simp; norm_num)).1 rfl
  field_simp at this; norm_num at this
theorem faster_by_F : ¬ ∀ m s f q : ℝ, 0 < m → 0 < f → 0 < q → s / (f / m) = s / (f / q) * (q / m) := by
  intro h; have := h 1 1 1 2 one_pos one_pos two_pos; norm_num at this

end MGE1F
#print axioms MGE1F.partition_F
#print axioms MGE1F.mean_height_F
#print axioms MGE1F.energy_slope_F
#print axioms MGE1F.edge_is_formB_F
#print axioms MGE1F.edge_number_F
#print axioms MGE1F.kappa_formula_F
#print axioms MGE1F.settling_F
#print axioms MGE1F.fast_is_dense_F
#print axioms MGE1F.fast_is_slow_moving_F
#print axioms MGE1F.any_kappa_F
#print axioms MGE1F.squeeze_heat_F
#print axioms MGE1F.beyond_edge_F
#print axioms MGE1F.short_of_edge_F
#print axioms MGE1F.halo_never_opens_F
#print axioms MGE1F.free_energy_F
#print axioms MGE1F.total_energy_F
#print axioms MGE1F.least_time_F
#print axioms MGE1F.pressure_sets_scale_F
#print axioms MGE1F.kappa_pressure_F
#print axioms MGE1F.half_needs_F
#print axioms MGE1F.faster_by_F
