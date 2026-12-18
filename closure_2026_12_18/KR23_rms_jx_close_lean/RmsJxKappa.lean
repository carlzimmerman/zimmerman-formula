/-
  RMS_JX_KAPPA — KR23 full-Jx RMS-matched kappa close value.

  Lane `closure_2026_12_18/KR23_rms_jx_close_lean`. Charter FROZEN_CRITERIA.md committed alone
  before this file/script/number.

  For the full-Jx measure p_c(y) ∝ y^2 (1+y)^c exp(-c y), integration by parts gives the
  exact recurrence c*E[y^2] = 3 + 4*E[y] (named hypothesis hrec).  At the RMS-matched point
  E[y^2] = 1 (hq), E[y] = (c-3)/4 and the TVP Gaussian-dictionary ratio gives
      kappa^2 = 32 / (3*pi*(c-3)^2)                    (rms_jx_kappa_sq).
  The committed rational enclosure astra_63_push/day17/rms.py gives 6.608554 < c < 6.608555;
  with 3.1415 < pi < 3.1416 and the dictionary ratio,
      0.5106 < kappa < 0.5107                          (rms_jx_kappa_bracket),
      1/2 < kappa and kappa - 1/2 < 0.011              (rms_jx_close_to_half).
  Info only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
-/
import Mathlib.Tactic
import Mathlib.Analysis.Real.Pi.Bounds
open Real

theorem rms_jx_kappa_sq
    (c m q kappa : ℝ) (hc : 3 < c)
    (hrec : c * q = 3 + 4 * m) (hq : q = 1)
    (hkappa : kappa = (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt q / m) :
    kappa ^ 2 = 32 / (3 * Real.pi * (c - 3) ^ 2) := by
  have hpi : Real.pi ≠ 0 := Real.pi_pos.ne'
  rw [hq, mul_one] at hrec
  have hm : m = (c - 3) / 4 := by linarith
  have hm0 : m ≠ 0 := by rw [hm]; nlinarith
  rw [hkappa, hq, Real.sqrt_one, mul_one, hm]
  have hc0 : c - 3 ≠ 0 := by nlinarith
  field_simp [hpi, hm0, hc0]
  rw [Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)]
  ring

theorem rms_jx_kappa_pos
    (c m q kappa : ℝ) (hc : 3 < c)
    (hrec : c * q = 3 + 4 * m) (hq : q = 1)
    (hkappa : kappa = (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt q / m) :
    0 < kappa := by
  rw [hq, mul_one] at hrec
  have hm : m = (c - 3) / 4 := by linarith
  have hmpos : 0 < m := by rw [hm]; nlinarith
  rw [hkappa, hq, Real.sqrt_one, mul_one]
  have hpi : 0 < Real.pi := Real.pi_pos
  have hs : 0 < Real.sqrt (8 * Real.pi / 3) := Real.sqrt_pos.mpr (by positivity)
  positivity

theorem rms_jx_kappa_bracket
    (c m q kappa : ℝ) (hc : 3 < c)
    (hrec : c * q = 3 + 4 * m) (hq : q = 1)
    (hkappa : kappa = (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt q / m)
    (hc_lo : (6.608554 : ℝ) < c) (hc_hi : c < 6.608555)
    (hpi_lo : (3.1415 : ℝ) < Real.pi) (hpi_hi : Real.pi < 3.1416) :
    (0.5106 : ℝ) < kappa ∧ kappa < 0.5107 := by
  have hpos := rms_jx_kappa_pos c m q kappa hc hrec hq hkappa
  have hsq := rms_jx_kappa_sq c m q kappa hc hrec hq hkappa
  constructor
  · have hsq_lo : (0.5106 : ℝ) ^ 2 < kappa ^ 2 := by
      rw [hsq]
      rw [lt_div_iff₀ (by positivity : (0 : ℝ) < 3 * Real.pi * (c - 3) ^ 2)]
      field_simp
      nlinarith
    nlinarith [sq_nonneg (kappa - 0.5106)]
  · have hsq_hi : kappa ^ 2 < (0.5107 : ℝ) ^ 2 := by
      rw [hsq]
      rw [div_lt_iff₀ (by positivity : (0 : ℝ) < 3 * Real.pi * (c - 3) ^ 2)]
      field_simp
      nlinarith
    nlinarith [sq_nonneg (kappa - 0.5107)]

#print axioms rms_jx_kappa_sq
#print axioms rms_jx_kappa_pos
#print axioms rms_jx_kappa_bracket

theorem rms_jx_close_to_half
    (c m q kappa : ℝ) (hc : 3 < c)
    (hrec : c * q = 3 + 4 * m) (hq : q = 1)
    (hkappa : kappa = (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt q / m)
    (hc_lo : (6.608554 : ℝ) < c) (hc_hi : c < 6.608555)
    (hpi_lo : (3.1415 : ℝ) < Real.pi) (hpi_hi : Real.pi < 3.1416) :
    (1 / 2 : ℝ) < kappa ∧ kappa - 1 / 2 < 0.011 := by
  have hb := rms_jx_kappa_bracket c m q kappa hc hrec hq hkappa hc_lo hc_hi hpi_lo hpi_hi
  constructor <;> linarith

#print axioms rms_jx_close_to_half
