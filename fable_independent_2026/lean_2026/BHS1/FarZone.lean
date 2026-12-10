import BHS1.Stealth

/-!
# BHS1.FarZone — the law's radius, the held clock's strong field, and the weak-field AQUAL reduction

* `rM_sq`, `rM_unit`: r_M = sqrt(G M / a0) obeys G M / r_M^2 = a0 (y = 1 there).
* `strong_field_bounds`: for the law nu(y) = 1/2 + sqrt(1/4 + 1/y), y/(y + 1) <= y (nu(y) - 1) < 1, i.e.
  a0 y/(y+1) <= g - g_N < a0: a held clock in the strong field adds a constant a0 (the simple-mu boost).
* `weak_aqual`: the sympy weak-field EL_A of the reduced action (bhs1_derive.out, with Psi = r Phi' from EL_B) equals
  d/dr [r^2 g^2/(alpha + g)] = d/dr [r^2 mu(g/alpha) g], DRV1 S2b in vacuum. Variables: g = Phi', gp = Phi''.
-/

namespace BHS1

noncomputable def rM (GM a0 : ℝ) : ℝ := Real.sqrt (GM / a0)

theorem rM_sq (GM a0 : ℝ) (hGM : 0 < GM) (ha : 0 < a0) : rM GM a0 ^ 2 = GM / a0 := by
  unfold rM; rw [Real.sq_sqrt (by positivity)]

theorem rM_unit (GM a0 : ℝ) (hGM : 0 < GM) (ha : 0 < a0) : GM / rM GM a0 ^ 2 = a0 := by
  rw [rM_sq GM a0 hGM ha]; field_simp

noncomputable def nuB (y : ℝ) : ℝ := 1 / 2 + Real.sqrt (1 / 4 + 1 / y)

theorem strong_field_bounds (y : ℝ) (hy : 0 < y) :
    y / (y + 1) ≤ y * (nuB y - 1) ∧ y * (nuB y - 1) < 1 := by
  unfold nuB
  set s := Real.sqrt (1 / 4 + 1 / y) with hs
  have hs2 : s ^ 2 = 1 / 4 + 1 / y := Real.sq_sqrt (by positivity)
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hy1 : 0 < 1 / y := by positivity
  have hgt : 1 / 2 < s := by
    have h4 : (1/2:ℝ) ^ 2 < s ^ 2 := by rw [hs2]; linarith
    nlinarith
  have hle : s ≤ 1 / 2 + 1 / y := by
    have h2 : s ^ 2 ≤ (1 / 2 + 1 / y) ^ 2 := by
      rw [hs2]; have : 0 ≤ (1 / y) ^ 2 := by positivity
      nlinarith
    have : 0 ≤ 1 / 2 + 1 / y := by positivity
    nlinarith
  -- y (s - 1/2) = 1/(s + 1/2)
  have key : y * (1 / 2 + s - 1) * (s + 1 / 2) = 1 := by
    have : y * (s ^ 2 - 1 / 4) = 1 := by rw [hs2]; field_simp; ring
    nlinarith
  constructor
  · -- y (s - 1/2) >= y/(y+1)  <=>  1/(s + 1/2) >= y/(y+1)  <=>  s + 1/2 <= 1 + 1/y
    have hpos : 0 < s + 1 / 2 := by linarith
    have e : y * (1 / 2 + s - 1) = 1 / (s + 1 / 2) := by
      field_simp; linarith [key]
    rw [e, div_le_div_iff₀ (by linarith) hpos]
    have : y * (s + 1 / 2) ≤ y * (1 + 1 / y) := by nlinarith
    have h1 : y * (1 + 1 / y) = y + 1 := by field_simp
    linarith
  · have hpos : 0 < s + 1 / 2 := by linarith
    have e : y * (1 / 2 + s - 1) = 1 / (s + 1 / 2) := by
      field_simp; linarith [key]
    rw [e, div_lt_one hpos]; linarith

theorem weak_aqual (r g gp al : ℝ) (h : al + g ≠ 0) :
    (-al ^ 2 * r ^ 2 * gp + 2 * al ^ 2 * r * (al + g)
      + (al + g) ^ 2 * (-2 * al * r + r * (g + r * gp) + r * g)) / (al + g) ^ 2
    = 2 * r * g ^ 2 / (al + g) + r ^ 2 * gp * (g ^ 2 + 2 * al * g) / (al + g) ^ 2 := by
  field_simp; ring

end BHS1
