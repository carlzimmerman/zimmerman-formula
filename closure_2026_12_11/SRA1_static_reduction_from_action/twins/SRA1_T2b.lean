import SRA1_Legendre

/-! # SRA1 twin T2b (added by the lead): P_eq_iff with 2 p* in place of p* (must fail, on the arithmetic)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

theorem P_eq_iff_T2b {a0 K n n1 b pp : ℝ} (ha : 0 < a0) (hK : 0 < K) (hn : 0 < n) (hb : 0 < b)
    (hdom : K * |pp| / b < a0) :
    n1 / n - a0 * K * pp / (a0 - K * (|pp| / b)) = 0 ↔ pp = 2 * pstar a0 K n n1 b := by
  have hσ : |K * pp / b| = K * |pp| / b := by
    rw [abs_div, abs_mul, abs_of_pos hK, abs_of_pos hb]
  have hdom' : |K * pp / b| < a0 := by rw [hσ]; exact hdom
  have hd : 0 < a0 - K * |pp| / b := by linarith
  have e1 : a0 * K * pp / (a0 - K * (|pp| / b)) = b * (a0 * (K * pp / b) / (a0 - |K * pp / b|)) := by
    rw [hσ, ← mul_div_assoc]
    field_simp
  rw [e1]
  have e2 : n1 / n - b * (a0 * (K * pp / b) / (a0 - |K * pp / b|)) = 0 ↔
      n1 / (n * b) = a0 * (K * pp / b) / (a0 - |K * pp / b|) := by
    rw [sub_eq_zero]
    constructor
    · intro h; rw [div_mul_eq_div_div, h]; field_simp
    · intro h; rw [← h]; field_simp
  rw [e2, lg_inv ha hdom']
  unfold pstar
  constructor
  · intro h; rw [← h]; field_simp
  · intro h; rw [h]; field_simp

end SRA1
end
