/-
  TEMPERATURE_KAPPA — Lean certificate for K12 temperature-family values and asymptotics.

  Lane `deepseek_push/another_kappa_attempt`. Charter FROZEN_CRITERIA_K12.md (committed alone
  before the formal script).

  K9's temperature family p_c(y) ∝ y^2 (1+y)^c e^{-c y} has exact integer-c values
      kappa_1 = 8 sqrt(3)/(15 sqrt(pi)),  kappa_2 = sqrt(21)/(5 sqrt(pi)), ...
  and large-c asymptotic expansion
      kappa(c) = 1/2 + a_1/sqrt(c) + a_2/c + ...,
      a_1 = sqrt(2) (16 - 5 pi)/(8 sqrt(pi)) = 0.029126449961...

  Lean certifies the algebraic squares, the non-hits (via pi < 16/5), the conditional
  > 1/2 bounds, and the positivity of the leading asymptotic coefficient a_1. The moment
  integrals defining kappa_c and the asymptotic expansion are analytic (sympy/Gaussian
  moments), not formalised here.

  Information only relative to frozen v3s: TVP COMPLETION kappa = 1/2 DERIVED given
  TVP-1, TVP-T and the TVP-3 reading; frozen v3s kappa = 1/2 FITTED unchanged; no gate
  word moves; footings never pooled.
-/
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic

open Real

/-- Proved rational bound used throughout: pi < 16/5. -/
theorem pi_lt_16_5 : Real.pi < (16 : ℝ) / 5 := by
  nlinarith [Real.pi_lt_d2]

/-- Exact K12 temperature-family value at c = 1. -/
noncomputable def kT1 : ℝ := 8 * Real.sqrt 3 / (15 * Real.sqrt Real.pi)

/-- Exact K12 temperature-family value at c = 2. -/
noncomputable def kT2 : ℝ := Real.sqrt 21 / (5 * Real.sqrt Real.pi)

/-- Leading large-c asymptotic coefficient a_1 = sqrt(2)(16-5pi)/(8 sqrt(pi)). -/
noncomputable def asympA : ℝ :=
  Real.sqrt 2 * (16 - 5 * Real.pi) / (8 * Real.sqrt Real.pi)

theorem temp_c1_sq : kT1 ^ 2 = (64 : ℝ) / (75 * Real.pi) := by
  unfold kT1
  rw [div_pow, mul_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3),
    Real.sq_sqrt Real.pi_pos.le]
  field_simp [Real.pi_pos.ne']
  norm_num

theorem temp_c2_sq : kT2 ^ 2 = (21 : ℝ) / (25 * Real.pi) := by
  unfold kT2
  rw [div_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 21),
    Real.sq_sqrt Real.pi_pos.le]
  norm_num

theorem temp_c1_gt_half : kT1 > 1 / 2 := by
  have hpos : 0 < kT1 := by
    unfold kT1
    positivity
  have hsq : (1 / 2 : ℝ) ^ 2 < kT1 ^ 2 := by
    rw [temp_c1_sq]
    have hden : (0 : ℝ) < 75 * Real.pi := by positivity
    rw [lt_div_iff₀ hden]
    have hp : 75 * Real.pi < 240 := by
      have h := pi_lt_16_5
      nlinarith
    norm_num
    nlinarith
  have hdiff : 0 < kT1 - 1 / 2 := by
    by_contra hle
    have hle2 : kT1 ≤ 1 / 2 := by linarith [le_of_not_gt hle]
    have hle_sq : kT1 ^ 2 ≤ (1 / 2 : ℝ) ^ 2 := by nlinarith [hpos, hle2]
    linarith
  linarith

theorem temp_c2_gt_half : kT2 > 1 / 2 := by
  have hpos : 0 < kT2 := by
    unfold kT2
    positivity
  have hsq : (1 / 2 : ℝ) ^ 2 < kT2 ^ 2 := by
    rw [temp_c2_sq]
    have hden : (0 : ℝ) < 25 * Real.pi := by positivity
    rw [lt_div_iff₀ hden]
    have hp : 25 * Real.pi < 84 := by
      have h := pi_lt_16_5
      nlinarith
    norm_num
    nlinarith
  have hdiff : 0 < kT2 - 1 / 2 := by
    by_contra hle
    have hle2 : kT2 ≤ 1 / 2 := by linarith [le_of_not_gt hle]
    have hle_sq : kT2 ^ 2 ≤ (1 / 2 : ℝ) ^ 2 := by nlinarith [hpos, hle2]
    linarith
  linarith

theorem temp_c1_ne_half : kT1 ≠ 1 / 2 := by
  intro h
  have hsq : kT1 ^ 2 = (1 / 2 : ℝ) ^ 2 := by rw [h]
  rw [temp_c1_sq] at hsq
  have hden : (0 : ℝ) < 75 * Real.pi := by positivity
  have h2 : (1 / 2 : ℝ) ^ 2 * (75 * Real.pi) = 64 := by
    field_simp [Real.pi_pos.ne'] at hsq
    linarith
  have hp : 75 * Real.pi < 240 := by
    have h := pi_lt_16_5
    nlinarith
  norm_num at h2
  nlinarith

theorem temp_c2_ne_half : kT2 ≠ 1 / 2 := by
  intro h
  have hsq : kT2 ^ 2 = (1 / 2 : ℝ) ^ 2 := by rw [h]
  rw [temp_c2_sq] at hsq
  have hden : (0 : ℝ) < 25 * Real.pi := by positivity
  have h2 : (1 / 2 : ℝ) ^ 2 * (25 * Real.pi) = 21 := by
    field_simp [Real.pi_pos.ne'] at hsq
    linarith
  have hp : 25 * Real.pi < 84 := by
    have h := pi_lt_16_5
    nlinarith
  norm_num at h2
  nlinarith

theorem asymp_A_sq :
    asympA ^ 2 = (16 - 5 * Real.pi) ^ 2 / (32 * Real.pi) := by
  unfold asympA
  rw [div_pow, mul_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2),
    Real.sq_sqrt Real.pi_pos.le]
  norm_num
  ring

theorem asymp_A_pos : 0 < asympA := by
  unfold asympA
  have hnum : 0 < 16 - 5 * Real.pi := by
    have h := pi_lt_16_5
    linarith
  have h1 : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have h2 : 0 < 8 * Real.sqrt Real.pi := by
    have h8 : (0 : ℝ) < 8 := by norm_num
    exact mul_pos h8 (Real.sqrt_pos.mpr Real.pi_pos)
  exact div_pos (mul_pos h1 hnum) h2

theorem asymp_A_ne_zero : asympA ≠ 0 := ne_of_gt asymp_A_pos

#print axioms temp_c1_sq
#print axioms temp_c2_sq
#print axioms temp_c1_gt_half
#print axioms temp_c2_gt_half
#print axioms temp_c1_ne_half
#print axioms temp_c2_ne_half
#print axioms asymp_A_sq
#print axioms asymp_A_pos
#print axioms asymp_A_ne_zero
