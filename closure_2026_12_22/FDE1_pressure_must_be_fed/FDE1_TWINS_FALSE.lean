import Mathlib
/-! # FDE1, altered copies: each statement is a changed copy of a theorem of `FDE1.lean`, and its negation is proved -/
open Real Set MeasureTheory
namespace FDE1F

noncomputable def En (m p : ℝ) : ℝ := sqrt (m ^ 2 + p ^ 2)
theorem En0 {p : ℝ} (hp : 0 < p) : En 0 p = p := by unfold En; rw [zero_pow two_ne_zero, zero_add, sqrt_sq hp.le]
theorem I0 : ∫ p in Ioi (0:ℝ), exp (-p) = 1 := integral_exp_neg_Ioi_zero
theorem I1 : ∫ p in Ioi (0:ℝ), p * exp (-p) = 1 := by
  have h := integral_rpow_mul_exp_neg_mul_Ioi (a := 2) two_pos (one_pos : (0:ℝ) < 1)
  have e : ∀ z : ℝ, z ^ ((2:ℝ) - 1) = z := fun z => by norm_num
  simp only [e, one_mul] at h; rw [h, Gamma_two]; norm_num
theorem J0 : ∫ p in Ioi (0:ℝ), p ^ 0 * exp (-En 0 p) = 1 := by
  rw [← I0]; exact setIntegral_congr_fun measurableSet_Ioi fun p hp => by simp only [En0 hp]; ring
theorem J1 : ∫ p in Ioi (0:ℝ), p ^ 0 * En 0 p * exp (-En 0 p) = 1 := by
  rw [← I1]; exact setIntegral_congr_fun measurableSet_Ioi fun p hp => by simp only [En0 hp]; ring
theorem J2 : ∫ p in Ioi (0:ℝ), p ^ 0 * (p * (p / En 0 p)) * exp (-En 0 p) = 1 := by
  rw [← I1]; refine setIntegral_congr_fun measurableSet_Ioi fun p hp => ?_
  have q : p ≠ 0 := ne_of_gt hp
  simp only [En0 hp, div_self q]; ring

/-- half the energy -/
theorem pv_le_energy_F : ¬ ∀ m p : ℝ, 0 < p → p * (p / En m p) ≤ En m p / 2 := by
  intro h; have := h 0 1 one_pos; rw [En0 one_pos] at this; norm_num at this
/-- `n` in place of `n + 1` -/
theorem pv_average_F : ¬ ∀ (m : ℝ) (n : ℕ), ∫ p in Ioi (0:ℝ), p ^ n * (p * (p / En m p)) * exp (-En m p) = n * ∫ p in Ioi (0:ℝ), p ^ n * exp (-En m p) := by
  intro h; have := h 0 0; rw [J2] at this; norm_num at this
/-- `n + 2` in place of `n + 1` -/
theorem energy_floor_F : ¬ ∀ (m : ℝ) (n : ℕ), 0 ≤ m → (n + 2) * ∫ p in Ioi (0:ℝ), p ^ n * exp (-En m p) ≤ ∫ p in Ioi (0:ℝ), p ^ n * En m p * exp (-En m p) := by
  intro h; have := h 0 0 le_rfl; rw [J0, J1] at this; norm_num at this
/-- rest energy and two `k T` more -/
theorem rest_floor_F : ¬ ∀ (m : ℝ) (n : ℕ), 0 ≤ m → (m + 2) * ∫ p in Ioi (0:ℝ), p ^ n * exp (-En m p) ≤ ∫ p in Ioi (0:ℝ), p ^ n * En m p * exp (-En m p) := by
  intro h; have := h 0 0 le_rfl; rw [J0, J1] at this; norm_num at this
/-- half a `k T` of height -/
theorem height_average_F : ¬ (∫ z in Ioi (0:ℝ), z * exp (-z)) / (∫ z in Ioi (0:ℝ), exp (-z)) = 1 / 2 := by
  rw [I0, I1]; norm_num
/-- the rest may have `rho + p < 0` -/
theorem price_F : ¬ ∀ rp oth s P ρ w : ℝ, 0 < ρ → rp = s * P + oth → 1 + w = rp / ρ → s * P / ρ ≤ 1 + w := by
  intro h; have := h 0 (-1) 1 1 1 (-1) one_pos (by norm_num) (by norm_num); norm_num at this
/-- `2 pi` in place of `4 pi` in the price -/
theorem price_kappa_F : ¬ ∀ s P ρ w κ : ℝ, κ ^ 2 = 4 * π * P / ρ → s * P / ρ ≤ 1 + w → s * κ ^ 2 / (2 * π) ≤ 1 + w := by
  intro h; have p := pi_pos
  have := h 1 (1 / (4 * π)) 1 (1 / (4 * π) - 1) 1 (by field_simp) (by norm_num)
  have e : (1:ℝ) * 1 ^ 2 / (2 * π) = 2 * (1 / (4 * π)) := by field_simp; norm_num
  have q : 0 < 1 / (4 * π) := by positivity
  rw [e] at this; linarith
/-- `2 pi` in place of `4 pi` in the ceiling -/
theorem ceiling_F : ¬ ∀ s w κ : ℝ, 0 < s → s * κ ^ 2 / (4 * π) ≤ 1 + w → κ ≤ sqrt (2 * π * (1 + w) / s) := by
  intro h; have p := pi_pos
  have := h 1 (1 / (4 * π) - 1) 1 one_pos (by norm_num)
  have e : 2 * π * (1 + (1 / (4 * π) - 1)) / 1 = 1 / 2 := by field_simp; norm_num
  rw [e] at this
  have q : sqrt (1 / 2) < 1 := (sqrt_lt' one_pos).2 (by norm_num)
  linarith
/-- the pressure alone, without the energy -/
theorem half_bead_F : ¬ (2:ℝ) * (1 / 2) ^ 2 / (4 * π) = 1 / (16 * π) := by
  have p := pi_pos; rw [div_eq_div_iff (by positivity) (by positivity)]; intro h; nlinarith
/-- `5` in place of `7` -/
theorem half_three_F : ¬ (14 / 3 : ℝ) * (1 / 2) ^ 2 / (4 * π) = 5 / (24 * π) := by
  have p := pi_pos; rw [div_eq_div_iff (by positivity) (by positivity)]; intro h; nlinarith
/-- too small -/
theorem half_bead_number_F : ¬ 1 / (8 * π) < (0.0397:ℝ) := by
  have b := pi_lt_d4; have p := pi_pos; rw [not_lt, le_div_iff₀ (by positivity)]; nlinarith
/-- too small -/
theorem half_three_number_F : ¬ 7 / (24 * π) < (0.0927:ℝ) := by
  have b := pi_lt_d4; have p := pi_pos; rw [not_lt, le_div_iff₀ (by positivity)]; nlinarith
/-- never higher before -/
theorem never_lower_before_F : ¬ ∀ (ρ H f : ℝ → ℝ) (κ c G : ℝ), 0 ≤ κ * c → 0 ≤ G → (∀ t, 0 ≤ H t) → (∀ t, 0 ≤ f t) →
    (∀ t, HasDerivAt ρ (-(3 * H t * f t)) t) → ∀ t₁ t₂ : ℝ, t₁ ≤ t₂ → κ * c * sqrt (G * ρ t₁) ≤ κ * c * sqrt (G * ρ t₂) := by
  intro h
  have d : ∀ t : ℝ, HasDerivAt (fun t : ℝ => 10 - 3 * t) (-(3 * 1 * 1)) t := fun t => by
    have := ((hasDerivAt_id t).const_mul 3).const_sub 10
    simpa using this
  have := h (fun t => 10 - 3 * t) (fun _ => 1) (fun _ => 1) 1 1 1 (by norm_num) (by norm_num) (fun _ => by norm_num) (fun _ => by norm_num) d 0 1 (by norm_num)
  norm_num at this
/-- space thickens the medium instead of thinning it -/
theorem feeding_solution_F : ¬ ∀ K u : ℝ, 0 < u →
    HasDerivAt (fun u => K * ((cosh u - 1) / sinh u)) ((cosh u / sinh u) * (K * ((cosh u - 1) / sinh u)) + K) u := by
  intro h
  have s1 : 0 < sinh 1 := sinh_pos_iff.2 one_pos
  have c1 : 1 < cosh 1 := one_lt_cosh.2 one_ne_zero
  have a := h 1 1 one_pos
  have b := (((hasDerivAt_cosh 1).sub_const 1).div (hasDerivAt_sinh 1) s1.ne').const_mul 1
  have e := a.unique b
  have q : 0 < cosh 1 / sinh 1 * ((cosh 1 - 1) / sinh 1) := mul_pos (div_pos (by linarith) s1) (div_pos (by linarith) s1)
  have r : 1 * ((sinh 1 * sinh 1 - (cosh 1 - 1) * cosh 1) / sinh 1 ^ 2) = 1 - cosh 1 / sinh 1 * ((cosh 1 - 1) / sinh 1) := by field_simp
  rw [r] at e; linarith
/-- the whole angle -/
theorem half_angle_F : ¬ ∀ u : ℝ, 0 < u → (cosh u - 1) / sinh u = tanh u := by
  intro h; have a := h 1 one_pos
  have s1 : 0 < sinh 1 := sinh_pos_iff.2 one_pos
  have c1 : 1 < cosh 1 := one_lt_cosh.2 one_ne_zero
  rw [tanh_eq_sinh_div_cosh, div_eq_div_iff s1.ne' (by linarith)] at a
  have := cosh_sq 1; nlinarith
/-- `D` in place of its root -/
theorem today_F : ¬ ∀ D u : ℝ, 0 < D → D < 1 → sinh u = sqrt (D / (1 - D)) → (cosh u - 1) / sinh u = (1 - sqrt (1 - D)) / D := by
  intro h
  have e : sinh (arsinh 1) = sqrt ((1 / 2) / (1 - 1 / 2)) := by rw [sinh_arsinh]; norm_num
  have a := h (1 / 2) (arsinh 1) (by norm_num) (by norm_num) e
  rw [sinh_arsinh, cosh_arsinh] at a
  have k : sqrt (1 - 1 / 2 : ℝ) < 0.708 := (sqrt_lt' (by norm_num)).2 (by norm_num)
  have k2 : sqrt (1 + 1 ^ 2 : ℝ) < 1.4143 := (sqrt_lt' (by norm_num)).2 (by norm_num)
  have : (1 - sqrt (1 - 1 / 2 : ℝ)) / (1 / 2) = 2 * (1 - sqrt (1 - 1 / 2)) := by ring
  rw [this, div_one] at a; linarith
/-- one half after all -/
theorem feeding_number_F : ¬ sqrt (2 * π / 3) * ((1 - sqrt (1 - 0.685)) / sqrt 0.685) / 2 = (1 / 2 : ℝ) := by
  have b := pi_lt_d4; have p := pi_pos
  have x2 : sqrt (2 * π / 3) < 1.4473 := (sqrt_lt' (by norm_num)).2 (by nlinarith)
  have x0 : 0 < sqrt (2 * π / 3) := by positivity
  have y1 : (0.5612:ℝ) < sqrt (1 - 0.685) := lt_sqrt_of_sq_lt (by norm_num)
  have z1 : (0.8276:ℝ) < sqrt 0.685 := lt_sqrt_of_sq_lt (by norm_num)
  have q2 : (1 - sqrt (1 - 0.685)) / sqrt 0.685 < 0.5303 := by rw [div_lt_iff₀ (by linarith)]; nlinarith
  intro h; nlinarith

/-- only the medium's energy, not energy plus pressure -/
theorem cold_pays_F : ¬ ∀ (c H : ℝ → ℝ) (s e P : ℝ), (∀ t, HasDerivAt c (-(3 * H t) * (c t + s * P)) t) →
    ∀ t, HasDerivAt (fun t => c t + e * P) (-(3 * H t) * (c t + e * P)) t := by
  intro h
  have d : ∀ t : ℝ, HasDerivAt (fun _ : ℝ => (-1:ℝ)) (-(3 * (fun _ : ℝ => (1:ℝ)) t) * ((fun _ : ℝ => (-1:ℝ)) t + 1 * 1)) t := fun t => by
    have := hasDerivAt_const t (-1:ℝ); refine this.congr_deriv ?_; norm_num
  have a := h (fun _ => -1) (fun _ => 1) 1 2 1 d 0
  have b := (hasDerivAt_const (0:ℝ) (-1 + 2 * 1 : ℝ))
  have := a.unique b; norm_num at this

end FDE1F
