/-
BHE1: Lean certificate for the algebra of the note "The Black Hole Whose Surface Gravity Is a0".
Units G = c = hbar = k_B = 1. It certifies the algebraic statements of the note and nothing about physics:
the Schwarzschild a0 hole is a bookkeeping device for the posit "the vacuum length is a horizon", which is
equivalent to kappa = 1/2 (FITTED). Footings never pooled. Adopts nothing.
-/
import Mathlib

namespace BHE1_MUTATE
open Real

/-- Schwarzschild surface gravity a, horizon area pi/a^2, and Lambda = 32 pi a^2 give A Lambda = 32 pi^2. -/
theorem area_times_lambda (a Λ A : ℝ) (ha : 0 < a) (hΛ : Λ = 32 * π * a ^ 2) (hA : A = π / a ^ 2) :
    ¬ (A * Λ = 32 * π ^ 2) := by
  subst hΛ; subst hA; field_simp

/-- The entropy ratio: (A/4) over the de Sitter entropy 3 pi/Lambda is 8 pi/3. -/
theorem entropy_ratio (a Λ : ℝ) (ha : 0 < a) (hΛ : Λ = 32 * π * a ^ 2) :
    ¬ (((π / a ^ 2) / 4) / (3 * π / Λ) = 8 * π / 3) := by
  have hp := Real.pi_pos
  subst hΛ; field_simp; ring

/-- The Schwarzschild radius 1/(2a) satisfies r_s^2 Lambda = 8 pi, i.e. r_s = sqrt(8 pi) / sqrt(Lambda). -/
theorem radius_sq_times_lambda (a Λ : ℝ) (ha : 0 < a) (hΛ : Λ = 32 * π * a ^ 2) :
    ¬ ((1 / (2 * a)) ^ 2 * Λ = 8 * π) := by
  subst hΛ; field_simp; ring

/-- 32 pi^2 exceeds 12 pi, the largest A Lambda of any SdS horizon. -/
theorem exceeds_twelve_pi :
    ¬ (12 * π < 32 * π ^ 2) := by
  nlinarith [Real.pi_gt_three]

/-- Any SdS horizon (f(r) = 0, M >= 0) has A Lambda = 4 pi r^2 Lambda <= 12 pi. -/
theorem sds_horizon_bound (r M Λ : ℝ) (hr : 0 < r) (hM : 0 ≤ M)
    (hf : 1 - 2 * M / r - Λ * r ^ 2 / 3 = 0) :
    ¬ (4 * π * r ^ 2 * Λ ≤ 12 * π) := by
  have h1 : 0 ≤ 2 * M / r := by positivity
  have h2 : Λ * r ^ 2 ≤ 3 := by linarith
  nlinarith [Real.pi_pos]

/-- On an SdS horizon, f'(r) = 2M/r^2 - 2 Lambda r/3 equals (1 - Lambda r^2)/r. -/
theorem sds_fprime (r M Λ : ℝ) (hr : 0 < r) (hf : 1 - 2 * M / r - Λ * r ^ 2 / 3 = 0) :
    ¬ (2 * M / r ^ 2 - 2 * Λ * r / 3 = (1 - Λ * r ^ 2) / r) := by
  have hr0 : r ≠ 0 := ne_of_gt hr
  have hM : 2 * M / r = 1 - Λ * r ^ 2 / 3 := by linarith
  have hM2 : 2 * M / r ^ 2 = (2 * M / r) / r := by field_simp
  rw [hM2, hM]; field_simp; ring

/-- A black-hole horizon (f'(r) >= 0) has A Lambda <= 4 pi: nothing reaches 32 pi^2. -/
theorem bh_horizon_bound (r Λ : ℝ) (hr : 0 < r) (hfp : 0 ≤ (1 - Λ * r ^ 2) / r) :
    ¬ (4 * π * r ^ 2 * Λ ≤ 4 * π) := by
  have h : 0 ≤ 1 - Λ * r ^ 2 := by
    have := mul_nonneg hfp hr.le
    rwa [div_mul_cancel₀ _ (ne_of_gt hr)] at this
  nlinarith [Real.pi_pos]

/-- The SdS hole with surface gravity k sqrt(Lambda) has x = r_b sqrt(Lambda) solving x^2 + 2 k x - 1 = 0, so x < 1:
it sits inside the Nariai radius. -/
theorem near_nariai_root (k x : ℝ) (hk : 0 < k) (hx : 0 < x) (h : x ^ 2 + 2 * k * x - 1 = 0) :
    ¬ (x < 1) := by
  nlinarith [mul_pos hk hx]

/-- Alt footing: a^2 = a_c^2 / Omega rescales A Lambda to 32 pi^2 Omega. -/
theorem alt_area_times_lambda (a ac Λ Ω : ℝ) (hac : 0 < ac) (hΩ : 0 < Ω)
    (hΛ : Λ = 32 * π * ac ^ 2) (ha : a ^ 2 = ac ^ 2 / Ω) :
    ¬ ((π / a ^ 2) * Λ = 32 * π ^ 2 * Ω) := by
  rw [ha]; subst hΛ; field_simp

/-- Alt footing: the entropy ratio becomes (8 pi/3) Omega. -/
theorem alt_entropy_ratio (a ac Λ Ω : ℝ) (hac : 0 < ac) (hΩ : 0 < Ω)
    (hΛ : Λ = 32 * π * ac ^ 2) (ha : a ^ 2 = ac ^ 2 / Ω) :
    ¬ (((π / a ^ 2) / 4) / (3 * π / Λ) = 8 * π / 3 * Ω) := by
  have hp := Real.pi_pos
  rw [ha]; subst hΛ; field_simp; ring

/-- 8 pi/3 lies between 8.3775 and 8.3776. -/
theorem ratio_value :
    ¬ (8.3775 < 8 * π / 3 ∧ 8 * π / 3 < 8.3776) := by
  constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

end BHE1_MUTATE
