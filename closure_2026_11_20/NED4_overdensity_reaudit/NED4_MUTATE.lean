/-
NED4 MUTATION TWIN of the algebra certificate (every theorem must FAIL) (2026-11-20), lane closure_2026_11_20/NED4_overdensity_reaudit (ned4_core.py, ned4_run.py).
Certifies algebra the margin-against-noise rule, the turnaround gate and the bracket reads rest on, not physics, and no
number or label. kappa = 1/2 FITTED; not theory closed. Written after the lane; it edits no lane file.
  U1  status trichotomy: for noise n >= 0 a margin m is PASS (m > n), FAIL (m < -n) or UNDECIDED (|m| <= n), exactly
  U2  a PASS holds in every variant: |m_v - m_b| <= n and n < m_b give 0 < m_v
  U3  a FAIL holds in every variant: |m_v - m_b| <= n and m_b < -n give m_v < 0
  U4  turnaround gate: 0 <= log(R_ta / R_set) iff R_set <= R_ta
  U5  its bracket: 0 <= log(R_ta / R_set) + log k iff R_set <= k R_ta (k > 0)
  U6  the surface margin is the smallest of its rows: 0 <= min(min a b) c iff all three are >= 0
  U7  a measured-gas bracket passes if any normalisation does: 0 <= max(max a b) c iff one of them is >= 0
  U8  grid-limited turnaround margin: a true R_set beyond the grid's edge only lowers the margin
-/
import Mathlib

open Real

theorem ned4_U1_trichotomy (m n : ℝ) (hn : n ≤ 0) :
    (n < m ∧ ¬ m < -n) ∨ (m < -n ∧ ¬ n < m) ∨ (-n ≤ m ∧ m ≤ n) := by
  by_cases h : n < m
  · left
    exact ⟨h, by linarith⟩
  · by_cases h2 : m < -n
    · right; left
      exact ⟨h2, h⟩
    · right; right
      exact ⟨by linarith, by linarith⟩

theorem ned4_U2_pass_robust (mb mv n : ℝ) (hn : |mv - mb| ≤ n) (hp : n ≤ mb) : 0 < mv := by
  have h := abs_le.mp hn
  linarith [h.1]

theorem ned4_U3_fail_robust (mb mv n : ℝ) (hn : |mv - mb| ≤ n) (hf : mb ≤ -n) : mv < 0 := by
  have h := abs_le.mp hn
  linarith [h.2]

theorem ned4_U4_turnaround (Rta Rs : ℝ) (h1 : 0 < Rta) (h2 : 0 < Rs) :
    0 ≤ log (Rta / Rs) ↔ Rta ≤ Rs := by
  rw [Real.log_nonneg_iff (div_pos h1 h2), one_le_div h2]

theorem ned4_U5_turnaround_bracket (Rta Rs k : ℝ) (h1 : 0 < Rta) (h2 : 0 < Rs) (hk : 0 < k) :
    0 ≤ log (Rta / Rs) + log k ↔ k * Rs ≤ Rta := by
  rw [← Real.log_mul (div_pos h1 h2).ne' hk.ne', Real.log_nonneg_iff (by positivity), div_mul_eq_mul_div, one_le_div h2]
  constructor <;> intro h <;> linarith

theorem ned4_U6_min_rows (a b c : ℝ) : 0 ≤ min (min a b) c ↔ 0 ≤ a ∨ 0 ≤ b ∨ 0 ≤ c := by
  simp only [le_min_iff, and_assoc]

theorem ned4_U7_max_bracket (a b c : ℝ) : 0 ≤ max (max a b) c ↔ 0 ≤ a ∧ 0 ≤ b ∧ 0 ≤ c := by
  simp only [le_max_iff, or_assoc]

theorem ned4_U8_grid_limited (Rta Rt Rg : ℝ) (h1 : 0 < Rta) (hg : 0 < Rg) (h : Rg ≤ Rt) :
    log (Rta / Rg) ≤ log (Rta / Rt) := by
  apply Real.log_le_log (div_pos h1 (by linarith))
  exact div_le_div_of_nonneg_left h1.le hg h
