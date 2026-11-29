/-
NED5 MUTATION TWIN of the algebra certificate (every theorem must FAIL) (2026-11-20), lane closure_2026_11_20/NED5_formation_test (ned5_shells.py, ned5_run.py).
Certifies algebra the static check, the standing reads and the energy ledger rest on, not physics, and no number or
label. kappa = 1/2 FITTED; not theory closed. Written after the lane; it edits no lane file.
  V1  the support balance gh / (1 - gh / a0) = gN + gh holds iff gh^2 + gN gh = a0 gN (gh < a0): C-STATIC's equilibrium
  V2  the law's held field y = (-gN + sqrt(gN^2 + 4 gN a0)) / 2 solves y^2 + gN y = a0 gN
  V3  the law's halo of a point mass: (sqrt(1 + 4 x^2) - 1) / 2 = 2 x^2 / (sqrt(1 + 4 x^2) + 1)
  V4  W2's target: 1 + 4 * 60^2 = 14401, and the law's halo to 60 r_M, (sqrt 14401 - 1) / 2, lies between
      119/2 = 59.5 and 11901/200 = 59.505 M_b
  V5  the ledger's unit: G Mb^2 / r_M = Mb v_f^2 with r_M = sqrt(G Mb / a0), v_f^2 = sqrt(G Mb a0)
  V6  PAY1's closed forms: D_vir(X) = E_H(X) + (1/2) [sqrt(X (1 + X)) + arsinh(sqrt X)], so D_vir > E_H for X > 0
  V7  FLD1's wall: at r_w = 1.2 sqrt(G M / a0) the held field is a0 / 1.44
  V8  the flicker read: with the last three flip times t1 <= t2 <= t3 and T <= t1, all three lie after T
-/
import Mathlib

open Real

theorem ned5_V1_support_balance (a0 gN gh : ℝ) (ha : 0 < a0) (hg : gh < a0) :
    gh / (1 - gh / a0) = gN + gh ↔ gh ^ 2 + gN * gh = 2 * a0 * gN := by
  have hd : (0:ℝ) < a0 - gh := sub_pos.mpr hg
  have e : 1 - gh / a0 = (a0 - gh) / a0 := by
    field_simp
  rw [e, div_div_eq_mul_div, div_eq_iff hd.ne']
  constructor <;> intro h <;> nlinarith [h]

theorem ned5_V2_law_root (a0 gN : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ gN) :
    ((-gN + sqrt (gN ^ 2 + 4 * gN * a0)) / 2) ^ 2 + gN * ((-gN + sqrt (gN ^ 2 + 4 * gN * a0)) / 2) = 2 * a0 * gN := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  linear_combination (1 / 4) * hs

theorem ned5_V3_halo_identity (x : ℝ) :
    (sqrt (1 + 4 * x ^ 2) - 1) / 2 = x ^ 2 / (sqrt (1 + 4 * x ^ 2) + 1) := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have h0 : 0 ≤ sqrt (1 + 4 * x ^ 2) := sqrt_nonneg _
  have hd : sqrt (1 + 4 * x ^ 2) + 1 ≠ 0 := by linarith
  rw [eq_div_iff hd]
  linear_combination (1 / 2) * hs

theorem ned5_V4_w2_target :
    (1 + 4 * 60 ^ 2 : ℝ) = 14401 ∧
    (119 / 2 : ℝ) < (sqrt 14401 - 1) / 2 ∧ (sqrt 14401 - 1) / 2 < (1189 / 20 : ℝ) := by
  have h1 : (120:ℝ) < sqrt 14401 := by
    rw [Real.lt_sqrt (by norm_num)]
    norm_num
  have h2 : sqrt 14401 < (12001 / 100 : ℝ) := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  refine ⟨by norm_num, ?_, ?_⟩
  · linarith
  · linarith

theorem ned5_V5_ledger_unit (G Mb a0 : ℝ) (hG : 0 < G) (hM : 0 < Mb) (ha : 0 < a0) :
    G * Mb ^ 2 / sqrt (G * Mb / a0) = Mb * sqrt (G * Mb / a0) := by
  have hr : 0 < sqrt (G * Mb / a0) := sqrt_pos.mpr (by positivity)
  rw [div_eq_iff hr.ne', mul_assoc, ← Real.sqrt_mul (by positivity)]
  have e : G * Mb * a0 * (G * Mb / a0) = (G * Mb) ^ 2 := by
    field_simp
  rw [e, Real.sqrt_sq (by positivity)]
  ring

noncomputable def ned5_EH (X : ℝ) : ℝ :=
  (2 / 3) * X * sqrt X * arsinh (1 / sqrt X) - (2 / 3) * sqrt (X * (1 + X)) - (4 / 3) * arsinh (sqrt X)

noncomputable def ned5_Dvir (X : ℝ) : ℝ :=
  (2 / 3) * X * sqrt X * arsinh (1 / sqrt X) - (1 / 6) * sqrt (X * (1 + X)) - (5 / 6) * arsinh (sqrt X)

theorem ned5_V6_dvir_over_eh (X : ℝ) (hX : 0 < X) :
    ned5_Dvir X = ned5_EH X + (1 / 3) * (sqrt (X * (1 + X)) + arsinh (sqrt X)) ∧ ned5_EH X < ned5_Dvir X := by
  have e : ned5_Dvir X = ned5_EH X + (1 / 2) * (sqrt (X * (1 + X)) + arsinh (sqrt X)) := by
    unfold ned5_Dvir ned5_EH
    ring
  have p1 : 0 < sqrt (X * (1 + X)) := sqrt_pos.mpr (by positivity)
  have p2 : 0 < arsinh (sqrt X) := Real.arsinh_pos_iff.mpr (sqrt_pos.mpr hX)
  exact ⟨e, by rw [e]; linarith⟩

theorem ned5_V7_wall (G M a0 : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) :
    G * M / (1.2 * sqrt (G * M / a0)) ^ 2 = a0 / 1.2 := by
  rw [mul_pow, Real.sq_sqrt (by positivity)]
  field_simp
  ring

theorem ned5_V8_flicker (t1 t2 t3 T : ℝ) (h12 : t1 ≤ t2) (h23 : t2 ≤ t3) (h : T ≤ t3) :
    T ≤ t1 ∧ T ≤ t2 ∧ T ≤ t3 :=
  ⟨h, by linarith, by linarith⟩
