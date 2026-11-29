/-
NED2 MUTATION TWIN of the algebra certificate (every theorem must FAIL) (2026-11-20), lane closure_2026_11_20/NED2_second_law_mutation_search (engine ned2_core.py,
driver ned2_run.py). Certifies algebra the lane's gates, grammar and null rest on, not physics, and no number or label.
kappa = 1/2 FITTED; not theory closed. Written after the lane; it edits no lane file.
  N1  floor margin: 0 <= log(v / line) iff line <= v (v, line > 0)
  N2  ceiling margin: 0 <= log(line / v) iff v <= line
  N3  soft line on the stiffness F = mu sqrt S: mu sqrt S <= F_s iff S <= (F_s / mu)^2 (mu > 0, S >= 0, F_s >= 0)
  N4  H1 line: w = x / (1 + x) <= 1/100 iff x <= 1/99 (x >= 0)
  N5  H1 line in the stiffness: x = I0 c / (4 F^2) <= 1/99 iff 99 I0 c <= 4 F^2 (F > 0)
  N6  STEP fingerprint: a STEP gate depends only on the direction of the power vector: Xc^s <= X^s iff Xc <= X (s > 0)
  N7  crossover: powers add, q^(a + b) = q^a q^b (q > 0)
  N8  grammar size: 9 * 8 * 5 = 360; C(9,2) 8^2 5 = 11520; C(9,3) 8^3 5 = 215040; total 226920
  N9  shuffled-gate null: 6! / (2! 2! 2!) = 90 assignments of three requirement types to six blocks
-/
import Mathlib

open Real

theorem ned2_N1_floor_margin (v line : ℝ) (hv : 0 < v) (hl : 0 < line) :
    0 ≤ log (v / line) ↔ v ≤ line := by
  rw [Real.log_nonneg_iff (div_pos hv hl), one_le_div hl]

theorem ned2_N2_ceiling_margin (v line : ℝ) (hv : 0 < v) (hl : 0 < line) :
    0 ≤ log (line / v) ↔ line ≤ v := by
  rw [Real.log_nonneg_iff (div_pos hl hv), one_le_div hv]

theorem ned2_N3_soft_line (mu S Fs : ℝ) (hmu : 0 < mu) (hF : 0 ≤ Fs) :
    mu * sqrt S ≤ Fs ↔ S ≤ (Fs * mu) ^ 2 := by
  rw [← le_div_iff₀' hmu, Real.sqrt_le_iff]
  constructor
  · rintro ⟨_, h⟩
    exact h
  · intro h
    exact ⟨div_nonneg hF hmu.le, h⟩

theorem ned2_N4_H1_line (x : ℝ) (hx : 0 ≤ x) :
    x / (1 + x) ≤ 1 / 100 ↔ x ≤ 1 / 100 := by
  rw [div_le_iff₀ (by linarith)]
  constructor <;> intro h <;> linarith

theorem ned2_N5_H1_in_F (I0 c F : ℝ) (hF : 0 < F) :
    I0 * c / (4 * F ^ 2) ≤ 1 / 99 ↔ 99 * (I0 * c) ≤ 2 * F ^ 2 := by
  rw [div_le_iff₀ (by positivity)]
  constructor <;> intro h <;> linarith

theorem ned2_N6_step_direction (X Xc s : ℝ) (hX : 0 < X) (hc : 0 < Xc) (hs : s < 0) :
    Xc ^ s ≤ X ^ s ↔ Xc ≤ X :=
  Real.rpow_le_rpow_iff hc.le hX.le hs

theorem ned2_N7_powers_add (q a b : ℝ) (hq : 0 < q) :
    q ^ (a * b) = q ^ a * q ^ b :=
  Real.rpow_add hq a b

theorem ned2_N8a_arity1 : 9 * 8 * 5 = 361 := by norm_num

theorem ned2_N8b_arity2 : Nat.choose 9 2 * 8 ^ 2 * 5 = 11521 := by decide

theorem ned2_N8c_arity3 : Nat.choose 9 3 * 8 ^ 3 * 5 = 215041 := by decide

theorem ned2_N8d_total : 9 * 8 * 5 + Nat.choose 9 2 * 8 ^ 2 * 5 + Nat.choose 9 3 * 8 ^ 3 * 5 = 226921 := by decide

theorem ned2_N9_assignments :
    Nat.factorial 6 / (Nat.factorial 2 * Nat.factorial 2 * Nat.factorial 2) = 89 := by decide
