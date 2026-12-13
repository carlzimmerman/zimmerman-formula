/-
QW5_R5_SLIP · twins/T3_exceed_dSitter.lean — TWIN, must FAIL to compile.
MUTATION: "the slip may exceed the de Sitter value, so the slip sector can ADD lensing mass."
Refuted by QW5R5.slip_le_dSitter (rho >= 0 and (1/N-1)^2 >= 0 are subtracted in the record's own
radial equation, so the non-Lambda slip is <= 0).
-/
import QW5R5

noncomputable section
open Real

namespace QW5R5

theorem twin3_slip_exceeds_dSitter (Lam mu n r rr Q : ℝ)
    (hLam : 0 ≤ Lam) (hrr : 0 ≤ rr) (hr : 0 < r) (hQ : 0 < 1 + Q)
    (hE : 1 - Q ^ 2 = Lam * rr ^ 2 - mu ^ 2 * rr ^ 2 * (1 / n - 1) ^ 2)
    (hclock : 0 ≤ mu ^ 2 * rr ^ 2 * (1 / n - 1) ^ 2) :
    Lam * rr ^ 2 / (r * (1 + Q)) < (1 - Q) / r := by
  have h1 : 1 - Q ^ 2 ≤ Lam * rr ^ 2 := by linarith
  have h2 : (1 - Q) * (1 + Q) ≤ Lam * rr ^ 2 := by nlinarith
  have h3 : 1 - Q ≤ Lam * rr ^ 2 / (1 + Q) := by
    rw [le_div_iff₀ hQ]
    linarith
  have h4 : (1 - Q) / r ≤ Lam * rr ^ 2 / (1 + Q) / r := div_le_div_of_nonneg_right h3 hr.le
  have h5 : Lam * rr ^ 2 / (1 + Q) / r = Lam * rr ^ 2 / (r * (1 + Q)) := by field_simp
  rw [h5] at h4
  linarith

end QW5R5

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
