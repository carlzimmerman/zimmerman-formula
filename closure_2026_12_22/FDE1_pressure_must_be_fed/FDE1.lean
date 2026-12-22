import Mathlib
/-! # FDE1: the medium's heat pressure must be fed. What is proved (kappa is NOT derived here)
Units `k T = c = 1` for single pieces. `En m p = sqrt (m^2 + p^2)` is a piece's energy; `n + 1` is the number of directions it moves in.
1. `pv_le_energy`: `p v <= E` for every mass.
2. `pv_average`: in heat the average of `p v`, summed over the directions, is `n + 1` (one `k T` per direction), for every mass.
3. `energy_floor`: so the average energy is at least `(n + 1) k T`, for every mass. `rest_floor`: it is also at least the rest energy.
4. `height_average`: the energy of height above a floor with a constant holding force is `k T`.
5. `price`: if everything else dark has `rho + p >= 0`, then `1 + w >= s P/rho` for a medium with energy plus pressure `s P`.
6. `price_kappa`, `ceiling`: with `kappa^2 = 4 pi P/rho` this is `1 + w >= s kappa^2/(4 pi)`, or `kappa <= sqrt (4 pi (1 + w)/s)`.
7. `half_bead`, `half_three`, `half_bead_number`, `half_three_number`: at one half the price is `1/(8 pi)` (0.0397 to 0.0399) for `s = 2` and `7/(24 pi)` (0.0927 to 0.0930) for `s = 14/3`.
8. `never_lower_before`: a fed dark energy, and with it `a0 = kappa c sqrt (G rho)`, was never lower in the past.
9. `feeding_solution`, `half_angle`, `today`: with a constant vacuum feeding a bound medium at the rate `a0/c`, `y = K (cosh u - 1)/sinh u` solves the balance, equals `K tanh (u/2)`, and in terms of the dark share `D` today is `K (1 - sqrt (1 - D))/sqrt D`.
10. `feeding_number`: at `D = 0.685`, `s = 2` this gives kappa between 0.383 and 0.384.
Added after the criteria: 11. `cold_pays`: if the cold part `c` pays and `P` stays constant, `c + s P` thins exactly like matter, so all that is dark is matter plus a constant and the expansion does not change.
Premises: the medium (MGE1), general relativity's energy balance, `rho + p >= 0` for the rest, classical heat, the rate `a0/c`. -/
open Real Set MeasureTheory Filter Topology
namespace FDE1

noncomputable def En (m p : ℝ) : ℝ := sqrt (m ^ 2 + p ^ 2)

theorem le_En (m : ℝ) {p : ℝ} (_hp : 0 ≤ p) : p ≤ En m p := by
  unfold En; exact le_sqrt_of_sq_le (by nlinarith [sq_nonneg m])

theorem En_pos (m : ℝ) {p : ℝ} (hp : 0 < p) : 0 < En m p := lt_of_lt_of_le hp (le_En m hp.le)

theorem rest_le_En {m : ℝ} (p : ℝ) : m ≤ En m p := by
  unfold En; exact le_sqrt_of_sq_le (by nlinarith [sq_nonneg p])

theorem pv_le_energy (m : ℝ) {p : ℝ} (hp : 0 < p) : p * (p / En m p) ≤ En m p := by
  have h := En_pos m hp; have g := le_En m hp.le
  rw [← mul_div_assoc, div_le_iff₀ h]; nlinarith

theorem En_deriv (m : ℝ) {p : ℝ} (hp : 0 < p) : HasDerivAt (En m) (p / En m p) p := by
  have k : m ^ 2 + p ^ 2 ≠ 0 := by positivity
  have h := ((hasDerivAt_pow 2 p).const_add (m ^ 2)).sqrt k
  unfold En; refine h.congr_deriv ?_
  have q : sqrt (m ^ 2 + p ^ 2) ≠ 0 := by positivity
  field_simp; norm_num

theorem En_meas (m : ℝ) : Measurable (En m) := by unfold En; fun_prop

theorem base (k : ℕ) : IntegrableOn (fun p : ℝ => p ^ k * exp (-p)) (Ioi 0) := by
  have h := Real.GammaIntegral_convergent (s := (k:ℝ) + 1) (by positivity)
  refine h.congr_fun (fun x _ => ?_) measurableSet_Ioi
  simp [mul_comm]

/-- anything between 0 and `C p^k exp(-p)` is integrable -/
theorem dominated {f : ℝ → ℝ} (hf : Measurable f) (C : ℝ) (k : ℕ) (h : ∀ p : ℝ, 0 < p → 0 ≤ f p ∧ f p ≤ C * (p ^ k * exp (-p))) : IntegrableOn f (Ioi 0) := by
  refine Integrable.mono' ((base k).const_mul C) hf.aestronglyMeasurable ?_
  refine (ae_restrict_iff' measurableSet_Ioi).2 (Eventually.of_forall fun p hp => ?_)
  rw [norm_of_nonneg (h p hp).1]; exact (h p hp).2

theorem exp_En_le (m : ℝ) {p : ℝ} (hp : 0 ≤ p) : exp (-En m p) ≤ exp (-p) := exp_le_exp.2 (by linarith [le_En m hp])

theorem int_weight (m : ℝ) (k : ℕ) : IntegrableOn (fun p : ℝ => p ^ k * exp (-En m p)) (Ioi 0) := by
  have := En_meas m
  refine dominated (by fun_prop) 1 k fun p hp => ⟨by positivity, ?_⟩
  rw [one_mul]; exact mul_le_mul_of_nonneg_left (exp_En_le m hp.le) (by positivity)

theorem int_pv (m : ℝ) (n : ℕ) : IntegrableOn (fun p : ℝ => p ^ n * (p * (p / En m p)) * exp (-En m p)) (Ioi 0) := by
  have := En_meas m
  refine dominated (by fun_prop) 1 (n + 1) fun p hp => ⟨?_, ?_⟩
  · have := En_pos m hp; positivity
  · have h := En_pos m hp
    have r : p / En m p ≤ 1 := (div_le_one h).2 (le_En m hp.le)
    have r0 : 0 ≤ p / En m p := by positivity
    have a : p ^ n * (p * (p / En m p)) ≤ p ^ (n + 1) := by
      rw [pow_succ]; exact mul_le_mul_of_nonneg_left (by nlinarith) (by positivity)
    rw [one_mul]; exact mul_le_mul a (exp_En_le m hp.le) (exp_pos _).le (by positivity)

theorem pv_average (m : ℝ) (n : ℕ) :
    ∫ p in Ioi (0:ℝ), p ^ n * (p * (p / En m p)) * exp (-En m p) = (n + 1) * ∫ p in Ioi (0:ℝ), p ^ n * exp (-En m p) := by
  have d : ∀ p ∈ Ioi (0:ℝ), HasDerivAt (fun p : ℝ => p ^ (n + 1) * exp (-En m p))
      ((n + 1) * (p ^ n * exp (-En m p)) - p ^ n * (p * (p / En m p)) * exp (-En m p)) p := by
    intro p hp
    have h := (hasDerivAt_pow (n + 1) p).mul ((En_deriv m hp).neg.exp)
    refine h.congr_deriv ?_
    simp only [Nat.add_sub_cancel, Pi.neg_apply]; push_cast; ring
  have i := ((int_weight m n).const_mul ((n:ℝ) + 1)).sub (int_pv m n)
  have t : Tendsto (fun p : ℝ => p ^ (n + 1) * exp (-En m p)) atTop (𝓝 0) := by
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds (tendsto_pow_mul_exp_neg_atTop_nhds_zero (n + 1)) ?_ ?_
    · filter_upwards [eventually_ge_atTop (0:ℝ)] with p hp; positivity
    · filter_upwards [eventually_ge_atTop (0:ℝ)] with p hp
      exact mul_le_mul_of_nonneg_left (exp_En_le m hp) (by positivity)
  have c : ContinuousWithinAt (fun p : ℝ => p ^ (n + 1) * exp (-En m p)) (Ici 0) 0 := by
    unfold En; exact Continuous.continuousWithinAt (by fun_prop)
  have h := integral_Ioi_of_hasDerivAt_of_tendsto c d i t
  have s := integral_sub ((int_weight m n).const_mul ((n:ℝ) + 1)) (int_pv m n)
  rw [s, integral_const_mul] at h
  simp at h; linarith

theorem int_energy {m : ℝ} (hm : 0 ≤ m) (n : ℕ) : IntegrableOn (fun p : ℝ => p ^ n * En m p * exp (-En m p)) (Ioi 0) := by
  have me := En_meas m
  have h1 := ((base n).const_mul m).add (base (n + 1))
  refine Integrable.mono' h1 (by fun_prop) ?_
  refine (ae_restrict_iff' measurableSet_Ioi).2 (Eventually.of_forall fun p (hp : 0 < p) => ?_)
  have h := En_pos m hp
  have u : En m p ≤ m + p := by unfold En; exact sqrt_le_iff.2 ⟨by positivity, by nlinarith⟩
  rw [norm_of_nonneg (by positivity)]
  calc p ^ n * En m p * exp (-En m p) ≤ p ^ n * (m + p) * exp (-p) :=
        mul_le_mul (mul_le_mul_of_nonneg_left u (by positivity)) (exp_En_le m hp.le) (exp_pos _).le (by positivity)
    _ = _ := by simp only [Pi.add_apply]; ring

/-- the average energy is at least one `k T` per direction -/
theorem energy_floor {m : ℝ} (hm : 0 ≤ m) (n : ℕ) :
    (n + 1) * ∫ p in Ioi (0:ℝ), p ^ n * exp (-En m p) ≤ ∫ p in Ioi (0:ℝ), p ^ n * En m p * exp (-En m p) := by
  rw [← pv_average]
  refine setIntegral_mono_on (int_pv m n) (int_energy hm n) measurableSet_Ioi fun p hp => ?_
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (pv_le_energy m hp) (pow_nonneg (le_of_lt hp) n)) (exp_pos _).le

theorem rest_floor {m : ℝ} (hm : 0 ≤ m) (n : ℕ) :
    m * ∫ p in Ioi (0:ℝ), p ^ n * exp (-En m p) ≤ ∫ p in Ioi (0:ℝ), p ^ n * En m p * exp (-En m p) := by
  rw [← integral_const_mul]
  refine setIntegral_mono_on ((int_weight m n).const_mul m) (int_energy hm n) measurableSet_Ioi fun p hp => ?_
  have h : 0 ≤ p ^ n := pow_nonneg (le_of_lt hp) n
  have := mul_le_mul_of_nonneg_left (rest_le_En (m := m) p) h
  nlinarith [exp_pos (-En m p)]

theorem height_average : (∫ z in Ioi (0:ℝ), z * exp (-z)) / (∫ z in Ioi (0:ℝ), exp (-z)) = 1 := by
  have h := integral_rpow_mul_exp_neg_mul_Ioi (a := 2) two_pos (one_pos : (0:ℝ) < 1)
  have e : ∀ z : ℝ, z ^ ((2:ℝ) - 1) = z := fun z => by norm_num
  simp only [e, one_mul] at h
  rw [h, integral_exp_neg_Ioi_zero, Gamma_two]; norm_num

/-- `rp` = density plus pressure of everything dark; `oth` = the part that is not the medium -/
theorem price {rp oth s P ρ w : ℝ} (hρ : 0 < ρ) (h1 : rp = s * P + oth) (h2 : 0 ≤ oth) (h3 : 1 + w = rp / ρ) : s * P / ρ ≤ 1 + w := by
  rw [h3, h1]; exact div_le_div_of_nonneg_right (by linarith) hρ.le

theorem price_kappa {s P ρ w κ : ℝ} (hk : κ ^ 2 = 4 * π * P / ρ) (h : s * P / ρ ≤ 1 + w) : s * κ ^ 2 / (4 * π) ≤ 1 + w := by
  have p := pi_pos
  have e : s * κ ^ 2 / (4 * π) = s * P / ρ := by rw [hk]; field_simp
  rw [e]; exact h

theorem ceiling {s w κ : ℝ} (hs : 0 < s) (h : s * κ ^ 2 / (4 * π) ≤ 1 + w) : κ ≤ sqrt (4 * π * (1 + w) / s) := by
  refine le_sqrt_of_sq_le ?_
  have p := pi_pos
  rw [div_le_iff₀ (by positivity)] at h
  rw [le_div_iff₀ hs]; linarith

theorem half_bead : (2:ℝ) * (1 / 2) ^ 2 / (4 * π) = 1 / (8 * π) := by have p := pi_pos; field_simp; norm_num

theorem half_three : (14 / 3 : ℝ) * (1 / 2) ^ 2 / (4 * π) = 7 / (24 * π) := by have p := pi_pos; field_simp; norm_num

theorem half_bead_number : (0.0397:ℝ) < 1 / (8 * π) ∧ 1 / (8 * π) < 0.0399 := by
  have a := pi_gt_d4; have b := pi_lt_d4; have p := pi_pos
  constructor
  · rw [lt_div_iff₀ (by positivity)]; nlinarith
  · rw [div_lt_iff₀ (by positivity)]; nlinarith

theorem half_three_number : (0.0927:ℝ) < 7 / (24 * π) ∧ 7 / (24 * π) < 0.0930 := by
  have a := pi_gt_d4; have b := pi_lt_d4; have p := pi_pos
  constructor
  · rw [lt_div_iff₀ (by positivity)]; nlinarith
  · rw [div_lt_iff₀ (by positivity)]; nlinarith

theorem never_lower_before {ρ H f : ℝ → ℝ} {κ c G : ℝ} (hk : 0 ≤ κ * c) (hG : 0 ≤ G) (hH : ∀ t, 0 ≤ H t) (hf : ∀ t, 0 ≤ f t)
    (h : ∀ t, HasDerivAt ρ (-(3 * H t * f t)) t) {t₁ t₂ : ℝ} (ht : t₁ ≤ t₂) :
    κ * c * sqrt (G * ρ t₂) ≤ κ * c * sqrt (G * ρ t₁) := by
  have a : Antitone ρ := antitone_of_hasDerivAt_nonpos h fun t => by
    have := mul_nonneg (hH t) (hf t); simp only [Pi.zero_apply]; nlinarith
  exact mul_le_mul_of_nonneg_left (sqrt_le_sqrt (mul_le_mul_of_nonneg_left (a ht) hG)) hk

theorem feeding_solution {K u : ℝ} (hu : 0 < u) :
    HasDerivAt (fun u => K * ((cosh u - 1) / sinh u)) (-(cosh u / sinh u) * (K * ((cosh u - 1) / sinh u)) + K) u := by
  have q : sinh u ≠ 0 := (sinh_pos_iff.2 hu).ne'
  have h := (((hasDerivAt_cosh u).sub_const 1).div (hasDerivAt_sinh u) q).const_mul K
  refine h.congr_deriv ?_
  field_simp; ring

theorem half_angle {u : ℝ} (hu : 0 < u) : (cosh u - 1) / sinh u = tanh (u / 2) := by
  have q : sinh (u / 2) ≠ 0 := (sinh_pos_iff.2 (by linarith)).ne'
  have r : cosh (u / 2) ≠ 0 := (cosh_pos _).ne'
  have e1 : cosh u = cosh (u / 2) ^ 2 + sinh (u / 2) ^ 2 := by rw [← cosh_two_mul]; congr 1; ring
  have e2 : sinh u = 2 * sinh (u / 2) * cosh (u / 2) := by rw [← sinh_two_mul]; congr 1; ring
  have e3 := cosh_sq (u / 2)
  rw [e1, e2, tanh_eq_sinh_div_cosh, e3]; field_simp; ring

/-- `sinh u = sqrt (D/(1 - D))` today, `D` the dark share -/
theorem today {D u : ℝ} (h0 : 0 < D) (h1 : D < 1) (hs : sinh u = sqrt (D / (1 - D))) : (cosh u - 1) / sinh u = (1 - sqrt (1 - D)) / sqrt D := by
  have k : 0 < 1 - D := by linarith
  have a := sqrt_pos.2 h0; have b := sqrt_pos.2 k
  have c : cosh u = 1 / sqrt (1 - D) := by
    have e : cosh u ^ 2 = (1 / sqrt (1 - D)) ^ 2 := by
      rw [cosh_sq, hs, sq_sqrt (by positivity), div_pow, sq_sqrt k.le]; field_simp; ring
    exact (pow_left_inj₀ (cosh_pos u).le (by positivity) two_ne_zero).1 e
  rw [hs, c, sqrt_div h0.le]; field_simp

theorem feeding_number : (0.383:ℝ) < sqrt (2 * π / 3) * ((1 - sqrt (1 - 0.685)) / sqrt 0.685) / 2 ∧
    sqrt (2 * π / 3) * ((1 - sqrt (1 - 0.685)) / sqrt 0.685) / 2 < 0.384 := by
  have a := pi_gt_d4; have b := pi_lt_d4
  have x1 : (1.4471:ℝ) < sqrt (2 * π / 3) := lt_sqrt_of_sq_lt (by nlinarith)
  have x2 : sqrt (2 * π / 3) < 1.4473 := (sqrt_lt' (by norm_num)).2 (by nlinarith)
  have y1 : (0.5612:ℝ) < sqrt (1 - 0.685) := lt_sqrt_of_sq_lt (by norm_num)
  have y2 : sqrt (1 - 0.685) < 0.5613 := (sqrt_lt' (by norm_num)).2 (by norm_num)
  have z1 : (0.8276:ℝ) < sqrt 0.685 := lt_sqrt_of_sq_lt (by norm_num)
  have z2 : sqrt 0.685 < 0.8277 := (sqrt_lt' (by norm_num)).2 (by norm_num)
  have q1 : (0.5300:ℝ) < (1 - sqrt (1 - 0.685)) / sqrt 0.685 := by rw [lt_div_iff₀ (by linarith)]; nlinarith
  have q2 : (1 - sqrt (1 - 0.685)) / sqrt 0.685 < 0.5303 := by rw [div_lt_iff₀ (by linarith)]; nlinarith
  constructor <;> nlinarith

/-- `c` = cold density, losing what the medium gains; `e P` = the medium's energy, `V` = the constant vacuum -/
theorem cold_pays {c H : ℝ → ℝ} {s e P V : ℝ} (h : ∀ t, HasDerivAt c (-(3 * H t) * (c t + s * P)) t) (t : ℝ) :
    c t + e * P + V = (c t + s * P) + (V - (s - e) * P) ∧ HasDerivAt (fun t => c t + s * P) (-(3 * H t) * (c t + s * P)) t :=
  ⟨by ring, (h t).add_const _⟩

end FDE1

#print axioms FDE1.pv_average
#print axioms FDE1.energy_floor
#print axioms FDE1.rest_floor
#print axioms FDE1.height_average
#print axioms FDE1.price
#print axioms FDE1.price_kappa
#print axioms FDE1.ceiling
#print axioms FDE1.half_bead_number
#print axioms FDE1.half_three_number
#print axioms FDE1.never_lower_before
#print axioms FDE1.feeding_solution
#print axioms FDE1.half_angle
#print axioms FDE1.today
#print axioms FDE1.feeding_number
#print axioms FDE1.cold_pays
