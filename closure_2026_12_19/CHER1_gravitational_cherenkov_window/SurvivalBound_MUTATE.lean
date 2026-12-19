/-
CHER1: the inequality step from the loss rate to the allowed range.
D_loss = 2 * lM / I, with I = integral of the emission strength (I > 0), lM = c^2/a0 > 0.
(1) survival D_loss >= path  <->  I <= 2 lM / path;
(2) D_loss is antitone in I (stronger coupling, shorter loss distance);
(3) scaling the coupling amplitude by c scales I by c^2 and D_loss by 1/c^2 (mutation M3);
(4) the linear (EMS) form D = 1/(S G p^3 f) is antitone in S.
Information only; frozen v3s kappa = 1/2 FITTED.
-/
import Mathlib

theorem survive_iff (lM I P : ℝ) (hI : 0 < I) (hP : 0 < P) :
    P ≤ 2 * lM / I ↔ 2 * lM / P ≤ I := by
  rw [le_div_iff₀ hI, le_div_iff₀ hP, mul_comm]

theorem dloss_antitone (lM I I' : ℝ) (hl : 0 < lM) (hI : 0 < I) (h : I ≤ I') :
    2 * lM / I ≤ 2 * lM / I' := by
  apply div_le_div_of_nonneg_left (by linarith) hI h

theorem coupling_scaling (lM I c : ℝ) (hI : 0 < I) (hc : 0 < c) :
    2 * lM / (c ^ 2 * I) = (2 * lM / I) * c ^ 2 := by
  have : 0 < c ^ 2 := by positivity
  field_simp

theorem linear_antitone (S S' G p f : ℝ) (hS : 0 < S) (h : S ≤ S') (hG : 0 < G) (hp : 0 < p) (hf : 0 < f) :
    1 / (S * G * p ^ 3 * f) ≤ 1 / (S' * G * p ^ 3 * f) := by
  apply one_div_le_one_div_of_le (by positivity)
  have : 0 < G * p ^ 3 * f := by positivity
  nlinarith [mul_le_mul_of_nonneg_right h this.le]

#print axioms survive_iff
#print axioms dloss_antitone
#print axioms coupling_scaling
#print axioms linear_antitone
