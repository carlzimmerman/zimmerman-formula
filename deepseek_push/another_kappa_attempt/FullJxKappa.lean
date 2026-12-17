/-
  FULLJX_KAPPA — Lean concentration certificate for the K9 exact nonlinear J_x one-point law.

  Lane `deepseek_push/another_kappa_attempt`.  Charter FROZEN_CRITERIA_K9.md (committed alone
  before the formal script; mutation amendment committed alone before the script).

  The normalizable branch of the frozen v3s J_x potential is
      V(R) = -J_x(R) + Lambda = 2 a0^2 [y - ln(1+y)],  y = R/a0.
  Matching the quadratic term to the free TVP Gaussian with sigma = a0/sqrt 3 fixes
  beta = 3/(2 a0^2), giving p(y) = y^2 (1+y)^3 e^{-3y}/Z.  Its exact sympy moments are
      Z = 184/243,  m1 = <y> = 145/92,  m2 = <y^2> = 214/69,
      kappa_Jx = kappa_PT sqrt(m2)/m1 = 8 sqrt(2461)/(435 sqrt(pi)) = 0.5147325...
  so the full nonlinear J_x one-point law does NOT land on 1/2; equality would force
  pi = 630016/189225 rational.

  Lean certifies the algebraic-square identity, the unconditional non-hit, and the
  conditional >1/2 arithmetic (given the elementary bound pi < 630016/189225).  The
  measure-theoretic integral evaluation is analytic (sympy/mpmath), not formalised here.

  Information only relative to frozen v3s: TVP COMPLETION kappa = 1/2 DERIVED given
  TVP-1, TVP-T and the TVP-3 reading; frozen v3s kappa = 1/2 FITTED unchanged; no gate
  word moves; footings never pooled.
-/
import Mathlib.Analysis.Real.Pi.Irrational
import Mathlib.Tactic

open Real

/-- The exact K9 nonlinear-Jx value `kappa_Jx = 8 sqrt(2461)/(435 sqrt(pi))`. -/
noncomputable def kJx : ℝ := 8 * Real.sqrt 2461 / (435 * Real.sqrt Real.pi)

/-- Exact square of the K9 value. -/
theorem full_jx_kappa_sq :
    kJx ^ 2 = (157504 : ℝ) / (189225 * Real.pi) := by
  unfold kJx
  rw [div_pow, mul_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2461),
    Real.sq_sqrt Real.pi_pos.le]
  norm_num

/-- The exact K9 nonlinear-Jx value is not 1/2 (equality would make pi rational). -/
theorem full_jx_kappa_ne_half : kJx ≠ 1 / 2 := by
  intro h
  have hsq : kJx ^ 2 = (1 / 2 : ℝ) ^ 2 := by rw [h]
  rw [full_jx_kappa_sq] at hsq
  have hpi : Real.pi = (630016 : ℝ) / 189225 := by
    field_simp [Real.pi_pos.ne'] at hsq
    rw [eq_div_iff (by norm_num : (189225 : ℝ) ≠ 0)]
    nlinarith
  exact irrational_pi ⟨(630016 : ℚ) / 189225, by
    norm_num
    linarith⟩

/-- The exact K9 value is > 1/2, conditional on the elementary rational upper bound on pi. -/
theorem full_jx_kappa_gt_half_of_pi_lt
    (hpi : Real.pi < (630016 : ℝ) / 189225) : kJx > 1 / 2 := by
  have hkpos : 0 < kJx := by
    unfold kJx
    positivity
  have hsq : (1 / 2 : ℝ) ^ 2 < kJx ^ 2 := by
    rw [full_jx_kappa_sq]
    have h189 : (189225 : ℝ) * Real.pi < 630016 := by
      have hm := mul_lt_mul_of_pos_left hpi (by norm_num : (0 : ℝ) < 189225)
      have hsimp : (189225 : ℝ) * ((630016 : ℝ) / 189225) = 630016 := by norm_num
      linarith
    field_simp [Real.pi_pos.ne']
    nlinarith
  have hpos : 0 < kJx + 1 / 2 := by linarith
  have hdiff : 0 < kJx - 1 / 2 := by
    by_contra hle
    have hle2 : kJx ≤ 1 / 2 := by linarith [le_of_not_gt hle]
    have hle_sq : kJx ^ 2 ≤ (1 / 2 : ℝ) ^ 2 := by nlinarith [hkpos, hle2]
    linarith
  linarith

#print axioms full_jx_kappa_sq
#print axioms full_jx_kappa_ne_half
#print axioms full_jx_kappa_gt_half_of_pi_lt
