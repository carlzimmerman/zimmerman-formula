import SHL1

/-! SHL1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds).
The proof below is the true theorem's proof strategy applied to the planted statement. -/

namespace SHL1MUT

open SHL1

/-- M2 (planted): T3 with the source M_b alone (M_c dropped) while M_c != 0. -/
theorem M2_rest_iff_law_baryons_only {a0 G r q Mc Mb u g : ℝ} (ha : 0 < a0) (hG : 0 < G) (hr : 0 < r)
    (hu : u = G * (q - Mc) / (a0 * r ^ 2)) (hu0 : 0 ≤ u) (hu1 : u < 1) (hbq : 0 ≤ Mb + q)
    (hgdef : g = G * (Mb + q) / r ^ 2) (_hMc : Mc ≠ 0) :
    a0 * u / (1 - u) - G * (Mb + q) / r ^ 2 = 0 ↔ g ^ 2 / (a0 + g) = G * Mb / r ^ 2 := by
  have h1 : (1 - u) ≠ 0 := by linarith
  have hr2 : r ^ 2 ≠ 0 := by positivity
  have hg0 : 0 ≤ g := by rw [hgdef]; positivity
  have hag0 : a0 + g ≠ 0 := by linarith
  have hau : a0 * u = G * (q - Mc) / r ^ 2 := by rw [hu]; field_simp
  have hgm : g - a0 * u = G * Mb / r ^ 2 := by rw [hgdef, hau]; field_simp; ring
  rw [← hgdef, ← hgm]
  constructor
  · intro h
    have hg : g = a0 * u / (1 - u) := by linarith
    exact (law_of_held ha hu0 hu1 hg).1.symm
  · intro h
    have k : a0 * u * (a0 + g) = a0 * g := by
      have : g - a0 * u = g ^ 2 / (a0 + g) := h.symm
      rw [eq_div_iff hag0] at this
      linear_combination -this
    have k2 : g * (1 - u) = a0 * u := by
      have : a0 * (g * (1 - u) - a0 * u) = 0 := by linear_combination -k
      have := (mul_eq_zero.mp this).resolve_left ha.ne'
      linarith
    have : a0 * u / (1 - u) = g := by rw [div_eq_iff h1]; linarith
    linarith

end SHL1MUT
