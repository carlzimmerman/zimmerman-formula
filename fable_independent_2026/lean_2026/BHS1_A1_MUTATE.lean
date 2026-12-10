import BHS1

/-! BHS1 A1 MUTATE twin: each statement is wrong and must fail; exit 1 expected. -/
namespace BHS1A1M
open BHS1

-- M1: unbounded J' (J = x^2/2, K P = s): the saturation bound claimed for it
theorem m_unbounded (a0 s : ℝ) (ha : 0 < a0) (hs : 0 ≤ s) : s < a0 := by nlinarith

-- M2: the junction flux claimed to vanish on the law
theorem m_junction (a0 g r GM : ℝ) (ha : 0 < a0) (hg : 0 < g) (hr : r ≠ 0)
    (hlaw : g ^ 2 / (a0 + g) = GM / r ^ 2) : r ^ 2 * (a0 * g / (a0 + g)) = 0 := by
  field_simp at hlaw ⊢; nlinarith [hlaw]

-- M3: K0 with the wrong Painleve speed
theorem m_k0 (GM r w : ℝ) (hr : r ≠ 0) (hE : -GM / r + w ^ 2 / 2 = 0) : w ^ 2 = GM / r := by
  field_simp at hE ⊢; linarith

-- M4: flux vanishing without the bound
theorem m_flux (D rt : ℝ) (hrt : 0 < rt) : D = 0 := by
  nlinarith

-- M5: the drain bound claimed outside its range (s1 < 2c instead of c/2)
theorem m_drain (c s1 : ℝ) (mf : ℝ → ℝ) (hc : 0 < c) (hs1 : 0 < s1) (hs1c : s1 < 2 * c)
    (hdrain : ∀ s : ℝ, 0 < s → s ≤ s1 → mf s1 - mf s ≥ c * (s1 ^ 3 - s ^ 3))
    (hbound : ∀ s : ℝ, 0 < s → s ≤ s1 → |mf s| ≤ s ^ 4) : False := by
  have h1 := hdrain (s1 / 2) (by linarith) (by linarith)
  have h2 := hbound s1 hs1 le_rfl
  have h3 := hbound (s1 / 2) (by linarith) (by linarith)
  have a1 := le_abs_self (mf s1)
  have a2 := neg_abs_le (mf (s1 / 2))
  have key : c * (7 / 8 * s1 ^ 3) ≤ 17 / 16 * s1 ^ 4 := by nlinarith
  have hpos : 0 < s1 ^ 3 := by positivity
  nlinarith

end BHS1A1M
