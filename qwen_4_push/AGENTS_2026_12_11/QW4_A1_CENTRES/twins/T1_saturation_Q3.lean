import BHS1.Variations

/-! TWIN T1 (must FAIL to compile): the saturation bound under the FALSE hypothesis `Qf <= 3`.
At `Qf = 3` the slot factor is (3-1)^2 = 4 > 1, so the bound is false; the proof of the genuine
lemma cannot close it. A twin that compiles would mean the criteria were wrong. -/

set_option linter.unusedVariables false

namespace QW4A1

open BHS1.A6

theorem clockSlot_saturation_Q3 (mu K : ℝ) (G : M4) (T : Fin 4 → ℝ)
    (hK : 0 < K) (hd : det4 G < 0) (hQ0 : 0 < Qf G T) (hQ1 : Qf G T ≤ 3) :
    Lmu mu K G T ≤ Sg G * (mu ^ 2 / (2 * K)) := by
  have hdet : 0 < -det4 G := by linarith
  have hS : 0 ≤ Sg G := by
    rw [Sg]; exact inv_nonneg.mpr (Real.sqrt_nonneg _)
  have hsq : (Qf G T - 1) ^ 2 ≤ 1 := by
    have hprod : 0 ≤ Qf G T * (2 - Qf G T) := mul_nonneg (le_of_lt hQ0) (by linarith)
    nlinarith
  rw [Lmu]
  refine mul_le_mul_of_nonneg_left ?_ hS
  rw [div_le_div_iff_of_pos_right (by linarith : (0:ℝ) < 2 * K)]
  nlinarith [sq_nonneg mu, hsq, mul_nonneg (sq_nonneg mu) (sub_nonneg.mpr hsq)]

end QW4A1
