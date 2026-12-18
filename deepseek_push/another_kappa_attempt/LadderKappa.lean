/-
  LADDER_KAPPA — Lean certificate for the three K11 falsifier-ladder rivals not certified elsewhere.

  Lane `deepseek_push/another_kappa_attempt`. Charter FROZEN_CRITERIA_K15.md (committed alone
  a1463df954 before this Lean file / script).

  K11's exact candidate values:
    d=4 Gaussian:  kD4 = 8/(3 sqrt(3) pi) = 0.4900701...  (< 1/2)
    p=4 Gaussian:  kP4 = sqrt(sqrt(2)/6)  = 0.4854918...  (< 1/2)
    d=2 Gaussian:  kD2 = 2 sqrt(6)/(3 pi) = 0.5197979...  (> 1/2)
  All are != 1/2; the other seven rivals are certified in AnotherKappaFollowup,
  FullJxKappa, DictionaryKappa, ClosureKappa and RobustKappa.

  Elementary algebra only; no new dynamics; no gate word moves; frozen v3s unchanged.
-/
import TemperatureKappa
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic

open Real

/-- d = 4 Gaussian candidate from the K11 ladder: 8/(3 sqrt(3) pi). -/
noncomputable def kD4 : ℝ := 8 / (3 * Real.sqrt 3 * Real.pi)

/-- p = 4 Gaussian (d = 3) candidate from the K11 ladder: sqrt(sqrt(2)/6). -/
noncomputable def kP4 : ℝ := Real.sqrt (Real.sqrt 2 / 6)

/-- d = 2 Gaussian candidate from the K11 ladder: 2 sqrt(6)/(3 pi). -/
noncomputable def kD2 : ℝ := 2 * Real.sqrt 6 / (3 * Real.pi)

theorem d4_sq : kD4 ^ 2 = (64 : ℝ) / (27 * Real.pi ^ 2) := by
  unfold kD4
  rw [div_pow, mul_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)]
  norm_num

theorem p4_sq : kP4 ^ 2 = Real.sqrt 2 / 6 := by
  unfold kP4
  exact Real.sq_sqrt (by positivity)

theorem d2_sq : kD2 ^ 2 = (8 : ℝ) / (3 * Real.pi ^ 2) := by
  unfold kD2
  rw [div_pow, mul_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 6)]
  norm_num
  field_simp [Real.pi_pos.ne']
  norm_num

private lemma lt_half_of_sq_lt {k : ℝ} (hk : 0 ≤ k)
    (hsq : k ^ 2 < (1 / 2 : ℝ) ^ 2) : k < 1 / 2 := by
  by_contra hnot
  have hge : 1 / 2 ≤ k := le_of_not_gt hnot
  have hle : (1 / 2 : ℝ) ^ 2 ≤ k ^ 2 := by nlinarith [hk]
  linarith

private lemma gt_half_of_sq_gt {k : ℝ} (hk : 0 ≤ k)
    (hsq : (1 / 2 : ℝ) ^ 2 < k ^ 2) : k > 1 / 2 := by
  by_contra hnot
  have hle : k ≤ 1 / 2 := le_of_not_gt hnot
  have hle2 : k ^ 2 ≤ (1 / 2 : ℝ) ^ 2 := by nlinarith [hk]
  linarith

theorem d4_lt_half : kD4 < 1 / 2 := by
  have hpos : 0 ≤ kD4 := by unfold kD4; positivity
  apply lt_half_of_sq_lt hpos
  rw [d4_sq]
  have hpi := Real.pi_gt_d2
  have hpi2 : (256 : ℝ) < 27 * Real.pi ^ 2 := by
    have hp2 : (3.14 : ℝ) ^ 2 < Real.pi ^ 2 := by nlinarith [hpi, Real.pi_pos]
    nlinarith
  have hden : (0 : ℝ) < 27 * Real.pi ^ 2 := by positivity
  rw [div_lt_iff₀ hden]
  norm_num
  nlinarith

theorem d4_ne_half : kD4 ≠ 1 / 2 := ne_of_lt d4_lt_half

theorem p4_lt_half : kP4 < 1 / 2 := by
  have hpos : 0 ≤ kP4 := by unfold kP4; positivity
  apply lt_half_of_sq_lt hpos
  rw [p4_sq]
  have h2 : Real.sqrt 2 < (3 : ℝ) / 2 := by
    have hs := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)
    have hnon := Real.sqrt_nonneg 2
    nlinarith
  norm_num
  linarith

theorem p4_ne_half : kP4 ≠ 1 / 2 := ne_of_lt p4_lt_half

theorem d2_gt_half : kD2 > 1 / 2 := by
  have hpos : 0 ≤ kD2 := by unfold kD2; positivity
  apply gt_half_of_sq_gt hpos
  rw [d2_sq]
  have hpi := pi_lt_16_5
  have hpi2 : Real.pi ^ 2 < (256 : ℝ) / 25 := by
    nlinarith [hpi, Real.pi_pos]
  have hden : (0 : ℝ) < 3 * Real.pi ^ 2 := by positivity
  rw [lt_div_iff₀ hden]
  norm_num
  nlinarith

theorem d2_ne_half : kD2 ≠ 1 / 2 := ne_of_gt d2_gt_half

#print axioms d4_sq
#print axioms p4_sq
#print axioms d2_sq
#print axioms d4_lt_half
#print axioms d4_ne_half
#print axioms p4_lt_half
#print axioms p4_ne_half
#print axioms d2_gt_half
#print axioms d2_ne_half
