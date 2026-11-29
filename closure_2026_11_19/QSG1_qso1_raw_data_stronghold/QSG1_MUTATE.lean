/-
QSG1 mutation twin (2026-11-20): each theorem is a false variant of the same-numbered theorem in QSG1.lean (one factor,
sign or inequality changed) with the certificate's proof kept, and each MUST FAIL to compile. Two TRUE helpers
(qsg1_aux_T7, qsg1_aux_T8, copies of T7 and T8) compile; they are not twins.
kappa = 1/2 FITTED; not theory closed.
-/
import Mathlib

open Real

-- Helpers (TRUE, copied verbatim from QSG1.lean T7 and T8 under new names; they compile and are not twins). M9 uses them
-- so that its failure comes from its own mutation only.
theorem qsg1_aux_T7 (y : ℝ) (hy : 0 < y) : 0 < log (1 + y) - y / (1 + y) := by
  have h1 : 0 < 1 + y := by linarith
  have h1' : 1 + y ≠ 0 := h1.ne'
  have hinv : 0 < (1 + y)⁻¹ := inv_pos.mpr h1
  have hne : (1 + y)⁻¹ ≠ 1 := by
    rw [Ne, inv_eq_one]; intro h; linarith
  have key := log_lt_sub_one_of_pos hinv hne
  rw [log_inv] at key
  have e : y / (1 + y) = 1 - (1 + y)⁻¹ := by field_simp; ring
  rw [e]; linarith

theorem qsg1_aux_T8 (a b : ℝ) (ha : 0 ≤ a) (hab : a < b) :
    log (1 + a) - a / (1 + a) < log (1 + b) - b / (1 + b) := by
  have h1a : 0 < 1 + a := by linarith
  have h1b : 0 < 1 + b := by linarith
  have hx0 : 0 < (1 + a) / (1 + b) := div_pos h1a h1b
  have hx1 : (1 + a) / (1 + b) ≠ 1 := by
    intro h; rw [div_eq_one_iff_eq h1b.ne'] at h; linarith
  have key := log_lt_sub_one_of_pos hx0 hx1
  rw [log_div h1a.ne' h1b.ne'] at key
  have e1 : (1 + a) / (1 + b) - 1 = -((b - a) / (1 + b)) := by
    rw [div_sub_one h1b.ne']; ring
  have e2 : b / (1 + b) - a / (1 + a) = (b - a) / ((1 + a) * (1 + b)) := by
    rw [div_sub_div _ _ h1b.ne' h1a.ne']; ring
  have e3 : (b - a) / ((1 + a) * (1 + b)) ≤ (b - a) / (1 + b) := by
    apply div_le_div_of_nonneg_left (by linarith) h1b
    nlinarith
  linarith [e1, e2, e3, key]

-- M1: halving the duty cycle does not halve the e-fold time
theorem qsg1_M1 (tE eps lam D : ℝ) (htE : 0 < tE) (he0 : 0 < eps) (he1 : eps < 1) (hl : 0 < lam)
    (hD : 0 < D) :
    0 < tE * eps / (1 - eps) / (lam * D) ∧
    tE * eps / (1 - eps) / (lam * (D / 2)) = (1 / 2) * (tE * eps / (1 - eps) / (lam * D)) := by
  have h1 : 0 < 1 - eps := by linarith
  refine ⟨div_pos (div_pos (mul_pos htE he0) h1) (mul_pos hl hD), ?_⟩
  rw [show lam * (D / 2) = (lam * D) / 2 by ring, div_div_eq_mul_div]
  ring

-- M2: the seed needed is M exp(-dt / t_g), not M exp(+dt / t_g)
theorem qsg1_M2 (M dt tg : ℝ) :
    (M * exp (dt / tg)) * exp (dt / tg) = M := by
  rw [mul_assoc, ← exp_add]
  simp

-- M3: the growth time t_g ln(M / ms) makes ms into M, not 2 M
theorem qsg1_M3 (M ms tg : ℝ) (hM : 0 < M) (hms : 0 < ms) (htg : 0 < tg) :
    ms * exp (tg * log (M / ms) / tg) = 2 * M := by
  rw [mul_div_cancel_left₀ _ htg.ne', exp_log (div_pos hM hms)]
  field_simp

-- M4: the latest-seed rule with the mass ratio inverted
theorem qsg1_M4 (M ms tg T ts : ℝ) (hM : 0 < M) (hms : 0 < ms) (htg : 0 < tg) :
    M ≤ ms * exp ((T - ts) / tg) ↔ tg * log (ms / M) ≤ T - ts := by
  have hq : 0 < M / ms := div_pos hM hms
  constructor
  · intro h
    have h1 : M / ms ≤ exp ((T - ts) / tg) := by rw [div_le_iff₀' hms]; exact h
    have h2 : log (M / ms) ≤ (T - ts) / tg := (log_le_iff_le_exp hq).2 h1
    rw [le_div_iff₀ htg] at h2
    linarith
  · intro h
    have h2 : log (M / ms) ≤ (T - ts) / tg := by rw [le_div_iff₀ htg]; linarith
    have h1 : M / ms ≤ exp ((T - ts) / tg) := (log_le_iff_le_exp hq).1 h2
    rwa [div_le_iff₀' hms] at h1

-- M5: a later seed does not need less mass
theorem qsg1_M5 (M dt1 dt2 tg : ℝ) (hM : 0 ≤ M) (htg : 0 < tg) (h : dt1 ≤ dt2) :
    M * exp (-(dt1 / tg)) ≤ M * exp (-(dt2 / tg)) := by
  apply mul_le_mul_of_nonneg_left _ hM
  rw [exp_le_exp, neg_le_neg_iff]
  exact div_le_div_of_nonneg_right h htg.le

-- M6: the e-fold count is dt / t_g, not dt t_g
theorem qsg1_M6 (M0 dt tg : ℝ) (hM0 : 0 < M0) :
    log ((M0 * exp (dt / tg)) / M0) = dt * tg := by
  rw [mul_div_cancel_left₀ _ hM0.ne', log_exp]

-- M7: ln(1 + y) - y is not positive
theorem qsg1_M7 (y : ℝ) (hy : 0 < y) : 0 < log (1 + y) - y := by
  have h1 : 0 < 1 + y := by linarith
  have h1' : 1 + y ≠ 0 := h1.ne'
  have hinv : 0 < (1 + y)⁻¹ := inv_pos.mpr h1
  have hne : (1 + y)⁻¹ ≠ 1 := by
    rw [Ne, inv_eq_one]; intro h; linarith
  have key := log_lt_sub_one_of_pos hinv hne
  rw [log_inv] at key
  have e : y / (1 + y) = 1 - (1 + y)⁻¹ := by field_simp; ring
  rw [e]; linarith

-- M8: the NFW shape is not decreasing
theorem qsg1_M8 (a b : ℝ) (ha : 0 ≤ a) (hab : a < b) :
    log (1 + b) - b / (1 + b) < log (1 + a) - a / (1 + a) := by
  have h1a : 0 < 1 + a := by linarith
  have h1b : 0 < 1 + b := by linarith
  have hx0 : 0 < (1 + a) / (1 + b) := div_pos h1a h1b
  have hx1 : (1 + a) / (1 + b) ≠ 1 := by
    intro h; rw [div_eq_one_iff_eq h1b.ne'] at h; linarith
  have key := log_lt_sub_one_of_pos hx0 hx1
  rw [log_div h1a.ne' h1b.ne'] at key
  have e1 : (1 + a) / (1 + b) - 1 = -((b - a) / (1 + b)) := by
    rw [div_sub_one h1b.ne']; ring
  have e2 : b / (1 + b) - a / (1 + a) = (b - a) / ((1 + a) * (1 + b)) := by
    rw [div_sub_div _ _ h1b.ne' h1a.ne']; ring
  have e3 : (b - a) / ((1 + a) * (1 + b)) ≤ (b - a) / (1 + b) := by
    apply div_le_div_of_nonneg_left (by linarith) h1b
    nlinarith
  linarith [e1, e2, e3, key]

-- M9: the enclosed mass at R_v is M_h, not M_h / 2
theorem qsg1_M9 (Mh c Rv r : ℝ) (hMh : 0 < Mh) (hc : 0 < c) (hRv : 0 < Rv) (hr : 0 < r)
    (hrR : r ≤ Rv) :
    let m : ℝ → ℝ := fun y => log (1 + y) - y / (1 + y)
    Mh * m (Rv / (Rv / c)) / m c = Mh / 2 ∧
    0 < Mh * m (r / (Rv / c)) / m c ∧ Mh * m (r / (Rv / c)) / m c ≤ Mh := by
  intro m
  have hmc : 0 < m c := qsg1_aux_T7 c hc
  have hc' : c ≠ 0 := hc.ne'
  have hRv' : Rv ≠ 0 := hRv.ne'
  have hx : r / (Rv / c) = c * r / Rv := by field_simp
  have hRc : Rv / (Rv / c) = c := by field_simp
  have hy0 : 0 < r / (Rv / c) := div_pos hr (div_pos hRv hc)
  have hyc : r / (Rv / c) ≤ c := by
    rw [hx, div_le_iff₀ hRv]; nlinarith
  refine ⟨?_, ?_, ?_⟩
  · rw [hRc]; field_simp
  · exact div_pos (mul_pos hMh (qsg1_aux_T7 _ hy0)) hmc
  · rw [div_le_iff₀ hmc]
    have hle : m (r / (Rv / c)) ≤ m c := by
      rcases eq_or_lt_of_le hyc with h | h
      · rw [h]
      · exact le_of_lt (qsg1_aux_T8 _ _ hy0.le h)
    exact mul_le_mul_of_nonneg_left hle hMh.le

-- M10: the virial radius cube is 2 G M / (Delta H^2), not G M / (Delta H^2)
theorem qsg1_M10 (M Delta H G : ℝ) (hD : 0 < Delta) (hH : 0 < H) (hG : 0 < G) :
    3 * M / (4 * π * Delta * (3 * H ^ 2 / (8 * π * G))) = G * M / (Delta * H ^ 2) := by
  have hpi : 0 < π := pi_pos
  rw [div_eq_div_iff (by positivity) (by positivity)]
  field_simp
  ring
