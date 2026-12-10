import ELV2.Monotone

open Finset

namespace ELV2

variable {n : ℕ}

theorem JB_strictMono_twin {a0 : ℝ} (ha : 0 < a0) : StrictMonoFlux (n := n) (JB a0) := by
  intro u v huv
  set A := nrm u with hAdef
  set B := nrm v with hBdef
  have hA : 0 ≤ A := nrm_nonneg u
  have hB : 0 ≤ B := nrm_nonneg v
  have hAA : dot u u = A ^ 2 := (nrm_sq u).symm
  have hBB : dot v v = B ^ 2 := (nrm_sq v).symm
  have hc : dot u v ≤ A * B := dot_le u v
  have hD : dot (JB a0 u - JB a0 v) (u - v) =
      A / (a0 + A) * A ^ 2 - (A / (a0 + A) + B / (a0 + B)) * dot u v + B / (a0 + B) * B ^ 2 := by
    unfold JB
    rw [← hAdef, ← hBdef, muB_div ha hA, muB_div ha hB, dot_smul_sub, hAA, hBB]
  rw [hD]
  have hpA : 0 < a0 + A := by linarith
  have hpB : 0 < a0 + B := by linarith
  have hp : 0 ≤ A / (a0 + A) := div_nonneg hA hpA.le
  have hq : 0 ≤ B / (a0 + B) := div_nonneg hB hpB.le
  by_cases hAB : A = B
  · -- equal lengths: the difference is p |u - v|^2 with p > 0
    have hApos : 0 < A := by
      rcases hA.lt_or_eq with h | h
      · exact h
      · exfalso
        have hu : u = 0 := eq_zero_of_dot_self (by rw [hAA, ← h]; ring)
        have hv : v = 0 := eq_zero_of_dot_self (by rw [hBB, ← hAB, ← h]; ring)
        exact huv (hu.trans hv.symm)
    have hduv : 0 < dot (u - v) (u - v) := by
      rcases (dot_self_nonneg (u - v)).lt_or_eq with h | h
      · exact h
      · exact absurd (sub_eq_zero.1 (eq_zero_of_dot_self h.symm)) huv
    rw [dot_sub_sub, hAA, hBB] at hduv
    rw [← hAB] at hduv ⊢
    have hp' : 0 < A / (a0 + A) := div_pos hApos hpA
    have : A / (a0 + A) * A ^ 2 - (A / (a0 + A) + A / (a0 + A)) * dot u v + A / (a0 + A) * A ^ 2 =
        A / (a0 + A) * (A ^ 2 - 2 * dot u v + A ^ 2) := by ring
    rw [this]
    exact mul_pos hp' hduv
  · -- different lengths: the lower bound (A - B)(pA - qB) is positive
    have hlow : A / (a0 + A) * A ^ 2 - (A / (a0 + A) + B / (a0 + B)) * (A * B) + B / (a0 + B) * B ^ 2 ≤
        A / (a0 + A) * A ^ 2 - (A / (a0 + A) + B / (a0 + B)) * dot u v + B / (a0 + B) * B ^ 2 := by
      nlinarith [mul_le_mul_of_nonneg_left hc (add_nonneg hp hq)]
    have hsum : 0 < A + B := by
      rcases hA.lt_or_eq with h | h
      · linarith
      · rcases hB.lt_or_eq with h' | h'
        · linarith
        · exact absurd (h.symm.trans h') hAB
    have hne : (A - B) ^ 2 > 0 := by
      have : A - B ≠ 0 := sub_ne_zero.2 hAB
      positivity
    have hK : 0 < a0 * (A + B) + A * B := by nlinarith [mul_nonneg hA hB]
    have hid : A / (a0 + A) * A ^ 2 - (A / (a0 + A) + B / (a0 + B)) * (A * B) + B / (a0 + B) * B ^ 2 =
        (A - B) ^ 2 * (a0 * (A + B) + A * B) / ((a0 + A) * (a0 + B)) := by
      field_simp
      ring
    have hpos : 0 < (A - B) ^ 2 * (a0 * (A + B) + A * B) / ((a0 + A) * (a0 + B)) := by positivity
    linarith

end ELV2
