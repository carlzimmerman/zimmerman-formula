import SHL1

/-! SHL1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds).
The proof below is the true theorem's proof strategy applied to the planted statement. -/

namespace SHL1MUT

open SHL1

/-- M1 (planted): T1 with g^2 / (a0 - g) in place of g^2 / (a0 + g). -/
theorem M1_law_of_held_minus {a0 u g : ℝ} (ha : 0 < a0) (_hu0 : 0 ≤ u) (hu1 : u < 1)
    (hg : g = a0 * u / (1 - u)) (hag0 : a0 - g ≠ 0) :
    g - a0 * u = g ^ 2 / (a0 - g) := by
  have h1 : (1 - u) ≠ 0 := by linarith
  rw [eq_div_iff hag0, hg]; field_simp; ring

end SHL1MUT
