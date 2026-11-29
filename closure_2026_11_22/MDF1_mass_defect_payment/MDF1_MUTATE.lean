/-
MDF1 MUTATE twin (must FAIL) (2026-11-22). Lane closure_2026_11_22/MDF1_mass_defect_payment.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only algebraic identities the lane uses; no number or word.
  E1 with the WRONG-SIGN decrement (dn * e = +W): false, the proof must fail.
  P1 claimed for a TIMELIKE source (f1^2 < f0^2): false (a decrement can pay it), the proof must fail.
-/
import Mathlib

namespace MDF1

theorem E1_ledger_wrong_sign (n dn e Ef W : ℝ) :
    (n + dn) * e + (Ef + W) = n * e + Ef ↔ dn * e = W := by
  constructor <;> intro h <;> linarith

theorem P1_no_pay_timelike (J u0 u1 f0 f1 : ℝ) (hu : u0 ^ 2 - u1 ^ 2 = 1) (hf : f1 ^ 2 < f0 ^ 2) :
    ¬ (J * u0 = f0 ∧ J * u1 = f1) := by
  rintro ⟨h0, h1⟩
  subst h0; subst h1
  have key : (J * u0) ^ 2 - (J * u1) ^ 2 = J ^ 2 := by
    calc (J * u0) ^ 2 - (J * u1) ^ 2 = J ^ 2 * (u0 ^ 2 - u1 ^ 2) := by ring
      _ = J ^ 2 := by rw [hu]; ring
  have hJ := sq_nonneg J
  linarith

end MDF1
