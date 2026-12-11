import SHL1

/-! SHL1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds).
The proof below is the true theorem's proof strategy applied to the planted statement. -/

namespace SHL1MUT

open SHL1

/-- M4 (planted): T4(b) with the two signs exchanged. -/
theorem M4_stiff_restoring_swapped {a0 G Mb q r : ℝ} (ha : 0 < a0) (hG : 0 < G) (hMb : 0 < Mb) (_hq : 0 < q)
    (hr : 0 < r) (hc : cst a0 G q < r ^ 2) :
    (r ^ 2 < cst a0 G q * (1 + q / Mb) → acc a0 G Mb q r < 0) ∧
    (cst a0 G q * (1 + q / Mb) < r ^ 2 → 0 < acc a0 G Mb q r) := by
  rw [acc_eq ha hG hMb hr hc]
  have hden : 0 < r ^ 2 * (r ^ 2 - cst a0 G q) := mul_pos (by positivity) (by linarith)
  have hGM : 0 < G * Mb := mul_pos hG hMb
  constructor
  · intro h
    exact div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg hGM (by linarith)) hden
  · intro h
    exact div_pos (mul_pos hGM (by linarith)) hden

end SHL1MUT
