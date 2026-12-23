import Mathlib
/-! # KTN1 PROVER, CLASS: when is a0 free?
A law's energy with scale a0 = a: `W w K a p = (a^2/K) w(K p/a)`, K = 4 pi G, w any function of one number.
* `order_n`: the n-th derivative of W at zero pull is (a^2/K) (K/a)^n w^(n)(0), for every w and n.
* `second_order_free`: the second order never contains a. `a0_enters_iff`: every other order contains a exactly when w^(n)(0) is not zero.
* `silent_at_rest`: with w(0) = 0 and w'(0) = 0, orders 0, 1, 2 are the same for all a.
* `rest_energy`: with w(0) = s and all vacuum energy equal to W(0), kappa = sqrt(4 pi/s). `rest_energy_alt` for the critical density.
* `separate_constant`: one added constant makes every kappa possible again.
Derivatives are Mathlib's: `iteratedDeriv n w 0` is the true n-th derivative only where w has one (else a filler value).
Lean certifies that this follows from the definitions. It does not say that any law has a rest energy, or what s is.
kappa(s) is KDL1 `onescale` (r = s). kappa = 1/2 stays FITTED. No `sorry`, no `axiom`. -/
open Real
noncomputable section
namespace KTN1

/-- the law's energy -/
def W (w : ℝ → ℝ) (K a p : ℝ) : ℝ := a ^ 2 / K * w (K * p / a)

/-- the law's scale, as in VAC1 IND -/
def a0 (κ c G ρ : ℝ) : ℝ := κ * c * √(G * ρ)

lemma iter_scale (w : ℝ → ℝ) (A b : ℝ) (n : ℕ) :
    iteratedDeriv n (fun p => A * w (b * p)) = fun p => A * b ^ n * iteratedDeriv n w (b * p) := by
  induction n with
  | zero => funext p; simp
  | succ n ih =>
    funext p
    rw [iteratedDeriv_succ, ih, deriv_const_mul_field]
    have h := deriv_comp_mul_left b (iteratedDeriv n w) p
    rw [h, ← iteratedDeriv_succ, smul_eq_mul]; ring

/-- every order at zero pull -/
theorem order_n (w : ℝ → ℝ) (K a : ℝ) (n : ℕ) :
    iteratedDeriv n (W w K a) 0 = a ^ 2 / K * (K / a) ^ n * iteratedDeriv n w 0 := by
  have e : W w K a = fun p => a ^ 2 / K * w (K / a * p) := by
    funext p; unfold W; congr 2; ring
  rw [e, iter_scale]; simp

/-- the second order does not contain a -/
theorem second_order_free (w : ℝ → ℝ) {K a : ℝ} (hK : K ≠ 0) (ha : a ≠ 0) :
    iteratedDeriv 2 (W w K a) 0 = K * iteratedDeriv 2 w 0 := by
  rw [order_n]; field_simp

/-- a^2/a^n tells a from b unless n = 2 -/
lemma power_tells {a b : ℝ} (ha : 0 < a) (hb : 0 < b) {n : ℕ} (hn : n ≠ 2) (h : a ^ 2 / a ^ n = b ^ 2 / b ^ n) : a = b := by
  rcases Nat.lt_or_gt_of_ne hn with h2 | h2
  · interval_cases n
    · simp only [pow_zero, div_one] at h
      exact (pow_left_inj₀ ha.le hb.le two_ne_zero).1 h
    · field_simp at h; exact h
  · obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 + 2 := ⟨n - 3, by omega⟩
    have e : ∀ x : ℝ, 0 < x → x ^ 2 / x ^ (m + 1 + 2) = (x ^ (m + 1))⁻¹ := fun x hx => by
      rw [pow_add x (m + 1) 2]; field_simp
    rw [e a ha, e b hb] at h
    exact (pow_left_inj₀ ha.le hb.le (Nat.succ_ne_zero m)).1 (inv_injective h)

/-- **Where a0 enters.** Order n is the same for two different scales exactly when n = 2 or w has no term of order n. -/
theorem a0_enters_iff (w : ℝ → ℝ) {K a b : ℝ} (hK : 0 < K) (ha : 0 < a) (hb : 0 < b) (hab : a ≠ b) (n : ℕ) :
    iteratedDeriv n (W w K a) 0 = iteratedDeriv n (W w K b) 0 ↔ n = 2 ∨ iteratedDeriv n w 0 = 0 := by
  constructor
  · intro h
    by_contra hc
    push Not at hc
    obtain ⟨hn, hw⟩ := hc
    rw [order_n, order_n] at h
    have h1 := mul_right_cancel₀ hw h
    rw [div_pow, div_pow] at h1
    have hq : K ^ n / K ≠ 0 := by positivity
    have h2 : K ^ n / K * (a ^ 2 / a ^ n) = K ^ n / K * (b ^ 2 / b ^ n) := by
      calc _ = a ^ 2 / K * (K ^ n / a ^ n) := by ring
        _ = b ^ 2 / K * (K ^ n / b ^ n) := h1
        _ = _ := by ring
    exact hab (power_tells ha hb hn (mul_left_cancel₀ hq h2))
  · rintro (rfl | h)
    · rw [second_order_free w hK.ne' ha.ne', second_order_free w hK.ne' hb.ne']
    · rw [order_n, order_n, h, mul_zero, mul_zero]

/-- **Silent at rest.** With w(0) = 0 and w'(0) = 0: no energy, no slope, and the curvature K w''(0), for every scale a. -/
theorem silent_at_rest (w : ℝ → ℝ) (h0 : w 0 = 0) (h1 : deriv w 0 = 0) {K a : ℝ} (hK : K ≠ 0) (ha : a ≠ 0) :
    W w K a 0 = 0 ∧ deriv (W w K a) 0 = 0 ∧ iteratedDeriv 2 (W w K a) 0 = K * iteratedDeriv 2 w 0 := by
  refine ⟨by simp [W, h0], ?_, second_order_free w hK ha⟩
  have := order_n w K a 1
  rwa [iteratedDeriv_one, iteratedDeriv_one, h1, mul_zero] at this

/-! ## The adopted shape -/

/-- form B's energy function (FRE `W`, with argument K p) -/
def wB (u : ℝ) : ℝ := -u - log (1 - u)

lemma wB_deriv {u : ℝ} (hu : u < 1) : HasDerivAt wB (u / (1 - u)) u := by
  have h1 : (1 - u) ≠ 0 := by linarith
  have h := ((hasDerivAt_id u).neg).sub (((hasDerivAt_id u).const_sub 1).log h1)
  refine h.congr_deriv ?_
  simp only [id]; field_simp; ring

/-- the adopted shape is silent at rest -/
theorem adopted_silent : wB 0 = 0 ∧ deriv wB 0 = 0 := by
  refine ⟨by simp [wB], ?_⟩
  rw [(wB_deriv one_pos).deriv]; simp

/-! ## A rest energy -/

/-- the energy at zero pull -/
lemma W_rest (w : ℝ → ℝ) (K a : ℝ) : W w K a 0 = a ^ 2 / K * w 0 := by simp [W]

lemma rest_ratio (w : ℝ → ℝ) {κ c G ρ : ℝ} (hG : 0 < G) (hρ : 0 < ρ) :
    W w (4 * π * G) (a0 κ c G ρ) 0 = κ ^ 2 * w 0 / (4 * π) * (ρ * c ^ 2) := by
  have := pi_pos
  rw [W_rest, a0, mul_pow, mul_pow, sq_sqrt (by positivity)]; field_simp

/-- the vacuum energy is the part Ω of ρ c^2; a0 goes with ρ -/
theorem rest_energy_alt (w : ℝ → ℝ) {κ c G ρ Ω : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hk : 0 < κ) (hΩ : 0 < Ω) (hs : 0 < w 0) :
    W w (4 * π * G) (a0 κ c G ρ) 0 = Ω * (ρ * c ^ 2) ↔ κ = √(4 * π * Ω / w 0) := by
  have hp := pi_pos
  have hq : ρ * c ^ 2 ≠ 0 := by positivity
  have h3 : κ = √(4 * π * Ω / w 0) ↔ κ ^ 2 = 4 * π * Ω / w 0 := by
    constructor
    · intro h; rw [h, sq_sqrt (by positivity)]
    · intro h; rw [← h, sqrt_sq hk.le]
  rw [rest_ratio w hG hρ, h3, mul_left_inj' hq, div_eq_iff (by positivity), eq_div_iff hs.ne']
  constructor <;> intro h <;> linarith

/-- **All of the vacuum energy is the law's rest energy**: this holds exactly when kappa = sqrt(4 pi/s), s = w(0) > 0. -/
theorem rest_energy (w : ℝ → ℝ) {κ c G ρ : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hk : 0 < κ) (hs : 0 < w 0) :
    W w (4 * π * G) (a0 κ c G ρ) 0 = ρ * c ^ 2 ↔ κ = √(4 * π / w 0) := by
  have h := rest_energy_alt w hc hG hρ hk one_pos hs
  rwa [one_mul, mul_one] at h

/-- no positive vacuum energy comes from s ≤ 0 -/
theorem rest_energy_sign (w : ℝ → ℝ) {κ c G ρ : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hs : w 0 ≤ 0) :
    W w (4 * π * G) (a0 κ c G ρ) 0 ≠ ρ * c ^ 2 := by
  have hp := pi_pos
  rw [rest_ratio w hG hρ]
  have h1 : κ ^ 2 * w 0 / (4 * π) ≤ 0 := div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos (by positivity) hs) (by positivity)
  have h2 : 0 < ρ * c ^ 2 := by positivity
  nlinarith

/-- **The number sits in s.** With this premise, "kappa = 1/2" and "s = 16 pi" are the same sentence. -/
theorem half_is_sixteen_pi {s : ℝ} (hs : 0 < s) : √(4 * π / s) = 1 / 2 ↔ s = 16 * π := by
  have hp := pi_pos
  constructor
  · intro h
    have h2 := sq_sqrt (show 0 ≤ 4 * π / s by positivity)
    rw [h] at h2; field_simp at h2; linarith
  · rintro rfl
    rw [show 4 * π / (16 * π) = (1 / 2) ^ 2 by field_simp; norm_num, sqrt_sq (by norm_num)]

/-- every kappa > 0 comes from exactly one s > 0 -/
theorem s_is_kappa {κ : ℝ} (hk : 0 < κ) : ∃! s : ℝ, 0 < s ∧ √(4 * π / s) = κ := by
  have hp := pi_pos
  refine ⟨4 * π / κ ^ 2, ⟨by positivity, ?_⟩, ?_⟩
  · rw [show 4 * π / (4 * π / κ ^ 2) = κ ^ 2 by field_simp, sqrt_sq hk.le]
  · rintro s ⟨hs, h⟩
    have h2 := sq_sqrt (show 0 ≤ 4 * π / s by positivity)
    rw [h] at h2; rw [h2]; field_simp

/-- **A separate constant makes kappa free again.** For every w and every kappa one and only one constant B closes the sum;
B = 0 exactly when kappa^2 s = 4 pi. -/
theorem separate_constant (w : ℝ → ℝ) {c G ρ : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (κ : ℝ) :
    (∃! B : ℝ, W w (4 * π * G) (a0 κ c G ρ) 0 + B = ρ * c ^ 2) ∧
    (W w (4 * π * G) (a0 κ c G ρ) 0 + 0 = ρ * c ^ 2 ↔ κ ^ 2 * w 0 = 4 * π) := by
  have hp := pi_pos
  have hq : ρ * c ^ 2 ≠ 0 := by positivity
  refine ⟨⟨ρ * c ^ 2 - W w (4 * π * G) (a0 κ c G ρ) 0, by ring, fun B h => by simp only at h; linarith⟩, ?_⟩
  rw [add_zero, rest_ratio w hG hρ]
  constructor
  · intro h
    have h1 : κ ^ 2 * w 0 / (4 * π) = 1 := mul_right_cancel₀ hq (by rw [h, one_mul])
    rwa [div_eq_one_iff_eq (by positivity)] at h1
  · intro h; rw [h, div_self (by positivity), one_mul]

/-! ## Altered copies, proved false -/

/-- altered: "the third order is free of a0 as well" -/
theorem altered_third : ¬ ∀ (w : ℝ → ℝ) (K a b : ℝ), 0 < K → 0 < a → 0 < b →
    iteratedDeriv 3 (W w K a) 0 = iteratedDeriv 3 (W w K b) 0 := by
  intro h
  have h3 : iteratedDeriv 3 (fun u : ℝ => u ^ 3) 0 ≠ 0 := by
    simp [iteratedDeriv_succ, iteratedDeriv_zero]
  rcases (a0_enters_iff (fun u => u ^ 3) one_pos one_pos two_pos (by norm_num) 3).1 (h _ 1 1 2 one_pos one_pos two_pos) with h' | h'
  · exact absurd h' (by norm_num)
  · exact h3 h'

/-- altered: "a separate constant leaves kappa fixed" -/
theorem altered_constant : ¬ ∀ κ B : ℝ, 0 < κ → W (fun _ => 1) (4 * π * 1) (a0 κ 1 1 1) 0 + B = 1 * 1 ^ 2 → κ = √(4 * π / 1) := by
  intro h
  have key : ∀ κ : ℝ, 0 < κ → κ = √(4 * π / 1) := fun κ hk =>
    h κ (1 * 1 ^ 2 - W (fun _ => 1) (4 * π * 1) (a0 κ 1 1 1) 0) hk (by ring)
  have := (key 1 one_pos).trans (key 2 two_pos).symm
  norm_num at this

end KTN1

#print axioms KTN1.order_n
#print axioms KTN1.second_order_free
#print axioms KTN1.a0_enters_iff
#print axioms KTN1.silent_at_rest
#print axioms KTN1.adopted_silent
#print axioms KTN1.rest_energy
#print axioms KTN1.rest_energy_sign
#print axioms KTN1.rest_energy_alt
#print axioms KTN1.half_is_sixteen_pi
#print axioms KTN1.s_is_kappa
#print axioms KTN1.separate_constant
#print axioms KTN1.altered_third
#print axioms KTN1.altered_constant
