/-
NED3 MUTATION TWIN of the algebra certificate (every theorem must FAIL) (2026-11-20), lane closure_2026_11_20/NED3_native_layout_audit (ned3_core.py, ned3_run.py).
Certifies algebra the lane's re-grade and verdict words rest on, not physics, and no number or label.
kappa = 1/2 FITTED; not theory closed. Written after the lane; it edits no lane file.
  T1  RC100 at a galaxy's own line: with v scaled by g / line, g <= v (g / line) iff line <= v (line, g > 0)
  T2  the kernel-weighted orbit count is a weighted mean: it lies between the smallest and the largest shell value
  T3  mechanism 1's simplest key is delta_b times a time factor: (rho / m)^2 / (rho / D) = (rho / m) (D / m)
  T4  its soft line as a threshold on delta_b: c <= db D / (m0 a) iff c m0 a / D <= db (D, m0, a > 0)
  T5  verdict words: SURVIVES (some formula passes every bracket) excludes KILLED (no formula passes any bracket)
-/
import Mathlib

open Real

theorem ned3_T1_own_line (v line g : ℝ) (hl : 0 < line) (hg : 0 < g) :
    g ≤ v * (g / line) ↔ v ≤ line := by
  rw [mul_div_assoc', le_div_iff₀ hl]
  constructor <;> intro h <;> nlinarith

theorem ned3_T2_weighted_mean (n : ℕ) (w x : Fin n → ℝ) (hw : ∀ i, 0 ≤ w i) (hpos : 0 < ∑ i, w i)
    (lo hi : ℝ) (hlo : ∀ i, lo ≤ x i) (hhi : ∀ i, x i ≤ hi) :
    hi ≤ (∑ i, w i * x i) / (∑ i, w i) ∧ (∑ i, w i * x i) / (∑ i, w i) ≤ hi := by
  constructor
  · rw [le_div_iff₀ hpos, mul_comm, Finset.sum_mul]
    apply Finset.sum_le_sum
    intro i _
    nlinarith [mul_le_mul_of_nonneg_left (hlo i) (hw i)]
  · rw [div_le_iff₀ hpos, Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    nlinarith [mul_le_mul_of_nonneg_left (hhi i) (hw i)]

theorem ned3_T3_time_factor (rho m D : ℝ) (hr : 0 < rho) (hm : 0 < m) (hD : 0 < D) :
    (rho / m) ^ 2 / (rho / D) = (rho / m) * (m / D) := by
  field_simp

theorem ned3_T4_threshold (c db D m0 a : ℝ) (hD : 0 < D) (hm : 0 < m0) (ha : 0 < a) :
    c ≤ db * (D / (m0 * a)) ↔ c * m0 * a * D ≤ db := by
  rw [mul_div_assoc', le_div_iff₀ (by positivity), div_le_iff₀ hD]
  constructor <;> intro h <;> nlinarith

theorem ned3_T5_survives_excludes_killed (n : ℕ) (P : Fin n → Fin 4 → Prop) :
    (∃ f, ∃ b, P f b) → (∀ f b, P f b) := by
  rintro ⟨f, h⟩ hk
  exact hk f 0 (h 0)
