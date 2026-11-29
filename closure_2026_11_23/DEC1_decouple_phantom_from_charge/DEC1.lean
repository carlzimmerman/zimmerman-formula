/-
DEC1 algebra certificate (2026-11-23). Lane closure_2026_11_23/DEC1_decouple_phantom_from_charge.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only algebraic steps the lane uses; no number or word.
  T1 saturation (D-c): N + max(L - N, 0) = max(L, N): the charge part plus the field part is counted once.
  T2 inside the supply (N <= L) the total is the law's demand L.
  T3 keyless double count: a field part F that does not depend on the charge cannot give the total L both at N = 0
     and at N = L unless L = 0; with F = L the excess at N is N.
  T4 conformal invariance: the photon cone ratio (A a)/(A b) = a/b does not see a conformal factor A (no lensing).
  T5 lens extra iff cone split: for A, b > 0, (A a - B)/(A b) = a/b iff B = 0 (photons see a field part only where
     their cone differs from the graviton cone by the same function).
  T6 a lensing field part (0 < B < 1) makes photons slower than gravitons: sqrt(1 - B) < 1.
  T7 the slaved P at fixed Einstein mass 1 + S meets the supplied charge at x_s^2 = S^2 + S: Q_P(x_s) = S.
  T8 and it keeps rising beyond: Q_P(r) = (1+S) r^2/(r^2 + 1 + S) is strictly increasing (charge demanded, HRE1 edge).
-/
import Mathlib

namespace DEC1

theorem T1_saturation (N L : ℝ) : N + max (L - N) 0 = max L N := by
  rcases le_total L N with h | h
  · rw [max_eq_right (by linarith : L - N ≤ 0), max_eq_right h]; ring
  · rw [max_eq_left (by linarith : (0:ℝ) ≤ L - N), max_eq_left h]; ring

theorem T2_counted_once (N L : ℝ) (h : N ≤ L) : N + max (L - N) 0 = L := by
  rw [T1_saturation, max_eq_left h]

theorem T3_keyless (F L : ℝ) (h0 : F + 0 = L) (h1 : F + L = L) : L = 0 := by linarith

theorem T3b_keyless_excess (F L N : ℝ) (hF : F = L) : (F + N) - L = N := by rw [hF]; ring

theorem T4_conformal (A a b : ℝ) (hA : A ≠ 0) : (A * a) / (A * b) = a / b := mul_div_mul_left a b hA

theorem T5_lens_iff_cone (A a b B : ℝ) (hA : 0 < A) (hb : 0 < b) :
    (A * a - B) / (A * b) = a / b ↔ B = 0 := by
  have hAb : (0:ℝ) < A * b := mul_pos hA hb
  rw [div_eq_div_iff hAb.ne' hb.ne']
  constructor
  · intro h
    have : B * b = 0 := by nlinarith
    rcases mul_eq_zero.mp this with h' | h'
    · exact h'
    · exact absurd h' hb.ne'
  · intro h; rw [h]; ring

theorem T6_photon_slower (B : ℝ) (h0 : 0 < B) (h1 : B < 1) : Real.sqrt (1 - B) < 1 := by
  have := Real.sqrt_lt_sqrt (by linarith : (0:ℝ) ≤ 1 - B) (by linarith : 1 - B < 1)
  rwa [Real.sqrt_one] at this

theorem T7_continuity (S : ℝ) (hS : 0 < S) :
    (1 + S) * (S ^ 2 + S) / ((S ^ 2 + S) + 1 + S) = S := by
  have h : (S ^ 2 + S) + 1 + S ≠ 0 := by positivity
  rw [div_eq_iff h]; ring

theorem T8_rising (S r1 r2 : ℝ) (hS : 0 < S) (h1 : 0 < r1) (h12 : r1 < r2) :
    (1 + S) * r1 ^ 2 / (r1 ^ 2 + 1 + S) < (1 + S) * r2 ^ 2 / (r2 ^ 2 + 1 + S) := by
  have p1 : 0 < r1 ^ 2 + 1 + S := by positivity
  have p2 : 0 < r2 ^ 2 + 1 + S := by positivity
  rw [div_lt_div_iff₀ p1 p2]
  have hsq : r1 ^ 2 < r2 ^ 2 := by nlinarith
  nlinarith [mul_pos (by linarith : (0:ℝ) < 1 + S) (by linarith : (0:ℝ) < 1 + S)]

end DEC1
