import Mathlib
/-! # KTN1 PROVER, ROUTES: which premise carries the number
For each kind of premise met in this lane: the premise with its number q, and the proof that it is the sentence "kappa = f(q)".
* `share_is_kappa` (EDGE, CHARGE): a0^2 = 4 pi G P and P = q rho c^2. Then the share q is kappa: kappa = sqrt(4 pi q); 1/2 is q = 1/(16 pi).
* `rate_is_kappa` (WILD LOCK): a0 = q c sqrt(4 pi G rho). Then kappa = q sqrt(4 pi). `lock_value`: q = sqrt(8/pi) gives 4 sqrt 2.
* `cells_integral`, `cells_value`, `cells_half` (WILD CELLS): mean of k^2 over form B's own thresholds up to M; the energy k^2/(8 pi G); 1/2 needs ln(M/a0) = 16 pi + 3/2.
`cells_value` uses the large M form of the integral, ln(M/a0) - 3/2, as its premise.
Lean certifies that this follows from the premises as written. It does not say that a premise is true. kappa = 1/2 stays FITTED. -/
open Real
noncomputable section
namespace KTN1R

lemma sq_iff {κ y : ℝ} (hk : 0 < κ) (hy : 0 ≤ y) : κ ^ 2 = y ↔ κ = √y := by
  constructor
  · intro h; rw [← h, sqrt_sq hk.le]
  · intro h; rw [h, sq_sqrt hy]

/-- a0^2 in terms of kappa -/
lemma a_sq {a κ c G ρ : ℝ} (hG : 0 < G) (hρ : 0 < ρ) (ha : a = κ * c * √(G * ρ)) : a ^ 2 = κ ^ 2 * (c ^ 2 * G * ρ) := by
  rw [ha, mul_pow, mul_pow, sq_sqrt (by positivity)]; ring

/-- **EDGE, CHARGE.** With a0^2 = 4 pi G P the share P/(rho c^2) is kappa under another name -/
theorem share_is_kappa {a κ c G ρ P q : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hk : 0 < κ) (hq : 0 ≤ q)
    (ha : a = κ * c * √(G * ρ)) (hP : a ^ 2 = 4 * π * G * P) : P = q * (ρ * c ^ 2) ↔ κ = √(4 * π * q) := by
  have hp := pi_pos
  rw [a_sq hG hρ ha] at hP
  rw [← sq_iff hk (by positivity)]
  have hn : c ^ 2 * G * ρ ≠ 0 := by positivity
  have hm : 4 * π * G ≠ 0 := by positivity
  constructor
  · intro h; rw [h] at hP; exact mul_right_cancel₀ hn (by linear_combination hP)
  · intro h; rw [h] at hP; exact mul_left_cancel₀ hm (by linear_combination -hP)

theorem share_half {q : ℝ} (hq : 0 ≤ q) : √(4 * π * q) = 1 / 2 ↔ q = 1 / (16 * π) := by
  have hp := pi_pos
  rw [eq_comm, ← sq_iff (by norm_num) (by positivity)]
  constructor
  · intro h; field_simp; linarith
  · rintro rfl; field_simp; norm_num

/-- **LOCK.** A rate q sqrt(4 pi G rho) times c is kappa under another name -/
theorem rate_is_kappa {a κ c G ρ q : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (ha : a = κ * c * √(G * ρ)) :
    a = q * (c * √(4 * π * G * ρ)) ↔ κ = q * √(4 * π) := by
  have hp := pi_pos
  have hs : 0 < √(G * ρ) := by positivity
  have e : √(4 * π * G * ρ) = √(4 * π) * √(G * ρ) := by
    rw [show 4 * π * G * ρ = 4 * π * (G * ρ) by ring, sqrt_mul (by positivity)]
  rw [ha, e]
  have hn : c * √(G * ρ) ≠ 0 := by positivity
  constructor
  · intro h; exact mul_right_cancel₀ hn (by linear_combination h)
  · rintro rfl; ring

/-- LOCK's number -/
theorem lock_value : √(8 / π) * √(4 * π) = 4 * √2 := by
  have hp := pi_pos
  rw [← sqrt_mul (by positivity), show 8 / π * (4 * π) = 4 ^ 2 * 2 by field_simp; norm_num, sqrt_mul (by positivity), sqrt_sq (by norm_num)]

/-- LOCK's number is not one half -/
theorem lock_not_half : 4 * √2 ≠ (1 / 2 : ℝ) := by
  have : (1:ℝ) ≤ √2 := one_le_sqrt.2 (by norm_num)
  intro h; linarith

/-- **CELLS.** Mean of k^2 over form B's thresholds p(k) = 2 a^2/(a + k)^3, up to M -/
theorem cells_integral {a M : ℝ} (ha : 0 < a) (hM : 0 ≤ M) :
    ∫ k in (0:ℝ)..M, k ^ 2 * (2 * a ^ 2 / (a + k) ^ 3) =
      2 * a ^ 2 * (log ((a + M) / a) + 2 * a / (a + M) - a ^ 2 / (2 * (a + M) ^ 2) - 3 / 2) := by
  have pos : ∀ k ∈ Set.uIcc 0 M, 0 < a + k := fun k hk => by
    rw [Set.uIcc_of_le hM] at hk; linarith [hk.1]
  have d : ∀ k ∈ Set.uIcc 0 M, HasDerivAt (fun k => 2 * a ^ 2 * (log (a + k) + 2 * a * (a + k)⁻¹ - a ^ 2 / 2 * ((a + k) ^ 2)⁻¹))
      (k ^ 2 * (2 * a ^ 2 / (a + k) ^ 3)) k := fun k hk => by
    have hp := pos k hk
    have h1 : HasDerivAt (fun k => a + k) 1 k := (hasDerivAt_id k).const_add a
    have h2 := ((h1.log hp.ne').add ((h1.inv hp.ne').const_mul (2 * a))).sub (((h1.pow 2).inv (pow_ne_zero 2 hp.ne')).const_mul (a ^ 2 / 2))
    refine (h2.const_mul (2 * a ^ 2)).congr_deriv ?_
    simp only [Pi.pow_apply]
    field_simp; push_cast; ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt d]
  · have h := pos M (by simp)
    rw [log_div h.ne' ha.ne', add_zero]; field_simp; ring
  · refine ContinuousOn.intervalIntegrable ?_
    refine (continuousOn_id.pow 2).mul (continuousOn_const.div ((continuousOn_const.add continuousOn_id).pow 3) fun k hk => ?_)
    exact (pow_pos (pos k hk) 3).ne'

/-- CELLS: energy k^2/(8 pi G) per cell, mean 2 a^2 (L - 3/2), equal to rho c^2 -/
theorem cells_value {a κ c G ρ L : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hL : 3 / 2 < L) (ha : a = κ * c * √(G * ρ))
    (h : 2 * a ^ 2 * (L - 3 / 2) / (8 * π * G) = ρ * c ^ 2) : κ ^ 2 = 4 * π / (L - 3 / 2) := by
  have hp := pi_pos
  have hl : 0 < L - 3 / 2 := by linarith
  rw [a_sq hG hρ ha, div_eq_iff (by positivity)] at h
  rw [eq_div_iff hl.ne']
  exact mul_right_cancel₀ (show 2 * (c ^ 2 * G * ρ) ≠ 0 by positivity) (by linear_combination h)

/-- the logarithm that would give one half: a choice of cut-off is a choice of kappa -/
theorem cells_half {L : ℝ} (hL : 3 / 2 < L) : 4 * π / (L - 3 / 2) = (1 / 2) ^ 2 ↔ L = 16 * π + 3 / 2 := by
  have hl : L - 3 / 2 ≠ 0 := by linarith
  rw [div_eq_iff hl]
  constructor <;> intro h <;> linarith

/-- altered: "the share 1/(8 pi) gives one half as well" -/
theorem altered_share : √(4 * π * (1 / (8 * π))) ≠ 1 / 2 := by
  have hp := pi_pos
  intro h
  have h1 := (share_half (by positivity)).1 h
  field_simp at h1
  norm_num at h1

end KTN1R
#print axioms KTN1R.share_is_kappa
#print axioms KTN1R.share_half
#print axioms KTN1R.rate_is_kappa
#print axioms KTN1R.lock_value
#print axioms KTN1R.lock_not_half
#print axioms KTN1R.cells_integral
#print axioms KTN1R.cells_value
#print axioms KTN1R.cells_half
#print axioms KTN1R.altered_share
