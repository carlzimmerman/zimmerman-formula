import Mathlib
/-- the critical law speed squared w = (9/2) s (q^2-1)/(q^3-1), q = sqrt(1+X), closes the profile's first integral between Mb and (1+X) Mb -/
theorem critical_speed (s q : ℝ) (hs : 0 < s) (hq : 1 < q) :
    let w := (9/2) * s * (q^2 - 1) / (q^3 - 1)
    2 * w^2 - (2/3) * w^3 / s = 3 * (q*w)^2 - (2/3) * (q*w)^3 / s := by
  intro w
  have h : q^3 - 1 ≠ 0 := by nlinarith [sq_nonneg q, sq_nonneg (q-1)]
  have hs' : s ≠ 0 := hs.ne'
  have hw : w * (q^3 - 1) = (9/2) * s * (q^2 - 1) := by
    simp only [w]; field_simp
  have e : (2/3) * w^3 / s * (q^3 - 1) = 3 * w^2 * (q^2 - 1) := by
    have : (2/3) * w^3 / s * (q^3 - 1) = (2/3) * w^2 / s * (w * (q^3 - 1)) := by ring
    rw [this, hw]; field_simp; ring
  have e2 : (2/3) * (q*w)^3 / s = (2/3) * w^3 / s * (q^3 - 1) + (2/3) * w^3 / s := by ring
  rw [e2, e]; ring
/-- a tuner m' = e (g - gs) at rest fixes the response at gs whatever the drive -/
theorem tuner_fixes_response (e g gs : ℝ) (he : e ≠ 0) (h : e * (g - gs) = 0) : g = 2 * gs := by
  rcases mul_eq_zero.mp h with h | h
  · exact absurd h he
  · linarith
/-- pressure K rho^(4/3), rho = r^3: cs^2 = (4/3) K r; the cube-squared Jeans mass rho^2 (cs^2/rho)^3 does not depend on the density -/
theorem jeans_mass_const (K r : ℝ) (hr : r ≠ 0) : (r^3)^2 * ((4/3) * K * r / r^3)^3 = ((5/3) * K)^3 := by
  field_simp
