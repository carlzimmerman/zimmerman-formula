/-
TDK1 algebra certificate (2026-11-24). Lane closure_2026_11_24/TDK1_tidal_keyed_stiffness.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only the algebraic steps the lane uses; no number
is certified except the two numerals instantiated in W2 (copied from tdk1_numbers_MAIN_A1.out, canonical).
  W1 window lemma: f nonincreasing, q_l <= q_s, A <= f q_s, f q_l <= B  ==>  A <= B.
     So a stiff requirement A above the law-on ceiling B (A > B) cannot be met when the stiff epoch's q is not below
     the law-on set's q, for ANY nonincreasing f and ANY threshold (q scales out).
  W2 the instance: q_s = 1.801e5 (z 3400, 1 % quantile, lower bound), q_l = 21.83 (KiDS 300 kpc), A = (198/8.89e6)^2,
     B = (1/8.89e6)^2: no nonincreasing f meets both.
  S1 spherical tidal identity: m' = 4 pi r^2 rho, g = G m / r^2, g' = G m'/r^2 - 2 G m / r^3
     ==> g' - g/r = 4 pi G (rho - 3 m / (4 pi r^3)).
  S2 supply: (sqrt(1 + 4 x^2) - 1)/2 >= x - 1/2; hence x >= 60 ==> the law's charge inside x exceeds 59.5 M_b.
-/
import Mathlib

namespace TDK1_MUTATE

theorem W1_window (f : ℝ → ℝ) (hf : Antitone f) (qs ql A B : ℝ) (hq : ql ≤ qs)
    (hA : A ≤ f qs) (hB : f ql ≤ B) : B < A := by
  have := hf hq
  linarith

theorem W2_instance (f : ℝ → ℝ) (hf : Antitone f) :
    ¬ ((198 / 8890000 : ℝ) ^ 2 ≤ f 180100 ∧ f 21.83 ≤ (1 / 8890000 : ℝ) ^ 2) := by
  rintro ⟨hA, hB⟩
  have h := W1_window f hf 180100 21.83 _ _ (by norm_num) hA hB
  norm_num at h

theorem S1_tidal (G r m rho m' : ℝ) (hr : 0 < r) (hm' : m' = 4 * Real.pi * r ^ 2 * rho) :
    (G * m' / r ^ 2 - 2 * G * m / r ^ 3) - (G * m / r ^ 2) / r
      = 4 * Real.pi * G * (rho - 3 * m / (4 * Real.pi * r ^ 3)) := by
  subst hm'
  have hr0 : r ≠ 0 := ne_of_gt hr
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp
  ring

theorem S2_supply_lower (x : ℝ) (hx : 0 ≤ x) : x - 1 / 2 ≤ (Real.sqrt (1 + 4 * x ^ 2) - 1) / 2 := by
  have h2 : 2 * x ≤ Real.sqrt (1 + 4 * x ^ 2) := by
    apply Real.le_sqrt_of_sq_le
    nlinarith
  linarith

theorem S2_supply_wall (x : ℝ) (hx : 60 ≤ x) : (59.5 : ℝ) > (Real.sqrt (1 + 4 * x ^ 2) - 1) / 2 := by
  have h := S2_supply_lower x (by linarith)
  have h2 : 2 * x < Real.sqrt (1 + 4 * x ^ 2) := by
    apply Real.lt_sqrt_of_sq_lt
    nlinarith
  linarith

end TDK1_MUTATE
