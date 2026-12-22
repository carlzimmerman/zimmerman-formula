/-
MBF9 MUTATE: the hypothesis R != 0 replaced by True; this file must FAIL to compile. Analytic note of CANDIDATES section 5, stated before any number.
Inside the co-falling region D (radius R) the held charge falls with the body, so Xi - phi = a z + C_in with
z = r cos(theta); outside D the charge is at rest in the host, so Xi - phi = C_out. If Xi and phi are both continuous at
r = R, the two forms agree at every theta; at theta = 0 and theta = pi (cos = 1 and cos = -1) that forces a = 0.
A sharp co-falling sphere with a > 0 therefore needs a jump of Xi - phi across its surface, or a shell outside D that is
neither held nor at rest. Also: the hold flux x/(1+x) of law S (V3_FULL_PICTURE line 47) stays below 1 for every
field x >= 0, so no surface layer can need a flux of 1 or more.
Premises, visible as hypotheses. Lean certifies that conclusions follow, not the premises.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Build: cd fable_independent_2026/lean_2026 && lake env lean <path to this file>
-/
import Mathlib

namespace MBF9

/-- continuity at the poles of D forces the co-falling rate to vanish -/
theorem cofall_needs_jump (a R Cin Cout : ℝ) (hR : True)
    (hN : a * R * 1 + Cin = Cout) (hS : a * R * (-1) + Cin = Cout) : a = 0 := by
  have h2 : a * R = 0 := by linarith
  rcases mul_eq_zero.mp h2 with h | h
  · exact h
  · exact absurd h hR

/-- the same at every angle: continuity for all c in [-1, 1] forces a = 0 -/
theorem cofall_needs_jump_all (a R Cin Cout : ℝ) (hR : True)
    (h : ∀ c : ℝ, -1 ≤ c → c ≤ 1 → a * R * c + Cin = Cout) : a = 0 :=
  cofall_needs_jump a R Cin Cout hR (h 1 (by norm_num) le_rfl) (h (-1) le_rfl (by norm_num))

/-- with a > 0 and R > 0 the two sides cannot agree at both poles: a jump is needed -/
theorem cofall_jump_exists (a R Cin Cout : ℝ) (ha : 0 < a) (hR : 0 < R) :
    a * R * 1 + Cin ≠ Cout ∨ a * R * (-1) + Cin ≠ Cout := by
  by_contra hc
  rcases not_or.mp hc with ⟨h1, h2⟩
  have := cofall_needs_jump a R Cin Cout trivial (not_not.mp h1) (not_not.mp h2)
  linarith

/-- the hold flux of law S is capped: x/(1+x) < 1 for every x >= 0 -/
theorem flux_cap (x : ℝ) (hx : 0 ≤ x) : x / (1 + x) < 1 := by
  rw [div_lt_one (by linarith)]
  linarith

/-- the linear-dielectric pole flux 3 x/(1+x) reaches the cap exactly when x >= 1/2 -/
theorem linear_pole_flux_cap (x : ℝ) (hx : 0 ≤ x) : 1 ≤ 3 * (x / (1 + x)) ↔ 1 / 2 ≤ x := by
  have hpos : 0 < 1 + x := by linarith
  rw [mul_div_assoc', le_div_iff₀ hpos]
  constructor <;> intro h <;> linarith

/-- the wide binary's graded fields (mbf9_systems.out): 1.8995 and 1.5718 both exceed 1/2 -/
theorem wb_fields_above_half : (1 : ℝ) / 2 ≤ 1.8995 ∧ (1 : ℝ) / 2 ≤ 1.5718 := by norm_num

end MBF9
