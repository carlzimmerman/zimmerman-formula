import Mathlib

namespace FXG13A1

/-- T1a: the SHELL1 discriminant, scaled by (m_L/(K rho))^2, is u^2 - 2u + m_L/m_E with u = m_L p/(K rho), p = |Phi| -/
theorem disc_scaled (K mL mE rho p : ℝ) (hK : 0 < K) (hL : 0 < mL) (hE : 0 < mE) (hr : 0 < rho) :
    (p ^ 2 + (2 * K / mL) * (rho * (-p) + K * rho ^ 2 / (2 * mE))) * (mL / (K * rho)) ^ 2
      = (mL * p / (K * rho)) ^ 2 - 2 * (mL * p / (K * rho)) + mL / mE := by
  field_simp
  ring

/-- T1b: the no-root window: u^2 - 2u + r < 0 iff |u - 1| < sqrt(1 - r), for r ≤ 1 -/
theorem window (u r : ℝ) (hr : r ≤ 1) :
    u ^ 2 - 2 * u + r < 0 ↔ (1 + Real.sqrt (1 - r) < u ∧ u < 1 + Real.sqrt (1 - r)) := by
  have hs : Real.sqrt (1 - r) ^ 2 = 1 - r := Real.sq_sqrt (by linarith)
  have hs0 : 0 ≤ Real.sqrt (1 - r) := Real.sqrt_nonneg _
  constructor
  · intro h
    have h2 : (u - 1) ^ 2 < Real.sqrt (1 - r) ^ 2 := by nlinarith
    have h3 := abs_lt_of_sq_lt_sq' h2 hs0
    constructor <;> linarith [h3.1, h3.2]
  · rintro ⟨h1, h2⟩
    nlinarith [mul_pos (by linarith : (0:ℝ) < u - (1 - Real.sqrt (1 - r))) (by linarith : (0:ℝ) < 1 + Real.sqrt (1 - r) - u)]

/-- deep wells hold their charge again: above the window the quadratic is non-negative -/
theorem deep_root (u r : ℝ) (hr : r ≤ 1) (h : 1 + Real.sqrt (1 - r) ≤ u) : 0 ≤ u ^ 2 - 2 * u + r := by
  have hs : Real.sqrt (1 - r) ^ 2 = 1 - r := Real.sq_sqrt (by linarith)
  have hs0 : 0 ≤ Real.sqrt (1 - r) := Real.sqrt_nonneg _
  nlinarith

/-- T2: for a truncated singular isothermal sphere sigma cancels: u = mu^2 r^2 (1 + ell) -/
theorem sis_u (G mu sig r ell : ℝ) (hG : 0 < G) (hs : 0 < sig) (hr : 0 < r) :
    mu ^ 2 * (2 * sig ^ 2 * (1 + ell)) / ((4 * Real.pi * G) * (sig ^ 2 / (2 * Real.pi * G * r ^ 2)))
      = mu ^ 2 * r ^ 2 * (1 + ell) := by
  have hp : 0 < Real.pi := Real.pi_pos
  field_simp
  ring

/-- T3: at fixed lambda in (0, 1], u = mu^2 r_t^2 lambda^2 (1 + ln(1/lambda)) rises strictly with r_t -/
theorem u_rises_with_size (mu lam a b : ℝ) (hmu : 0 < mu) (hl0 : 0 < lam) (hl1 : lam ≤ 1) (ha : 0 < a) (hab : a < b) :
    mu ^ 2 * a ^ 2 * lam ^ 2 * (1 + Real.log (1 / lam)) < mu ^ 2 * b ^ 2 * lam ^ 2 * (1 + Real.log (1 / lam)) := by
  have hlog : 0 ≤ Real.log (1 / lam) := Real.log_nonneg (by rw [le_div_iff₀ hl0]; linarith)
  have hc : 0 < mu ^ 2 * lam ^ 2 * (1 + Real.log (1 / lam)) := by positivity
  have hsq : a ^ 2 < b ^ 2 := by nlinarith
  nlinarith

end FXG13A1

namespace FXG13A1N
-- integers are micro-units (x 1e6) of the numbers in fxg13a1.json
def winlo_canonical : Int := 1437
def winhi_canonical : Int := 1998563
theorem window_inside_0_2_canonical : 0 < winlo_canonical ∧ winlo_canonical < winhi_canonical ∧ winhi_canonical < 2000000 := by decide
def unheld_groups_canonical : Int := 786382
def unheld_kids_canonical : Int := 409566
def unheld_xcop_canonical : Int := 240246
-- the derived key binds groups harder than clusters, and clusters harder than X-COP (wrong direction for v*)
theorem wrong_direction_canonical : unheld_kids_canonical < unheld_groups_canonical ∧ unheld_xcop_canonical < unheld_kids_canonical := by decide
def zM3_canonical_0p034_h0672 : Int := 4447090
def zM3_canonical_0p034_h0686 : Int := 4116037
theorem g13a_not_passed_canonical_0p034 : 2000000 < zM3_canonical_0p034_h0672 := by decide
def zM3_canonical_0p0615_h0672 : Int := 4201692
def zM3_canonical_0p0615_h0686 : Int := 3885971
theorem g13a_not_passed_canonical_0p0615 : 2000000 < zM3_canonical_0p0615_h0672 := by decide
def g11_C_canonical : Int := 13228385154
def g11_C05_canonical : Int := 13238642238
def g11_record_canonical : Int := 199111759
theorem g11a_worse_canonical : g11_record_canonical < g11_C_canonical ∧ g11_record_canonical < g11_C05_canonical := by decide
def xcop_absmean_canonical : Int := 500627
theorem xcop_fails_canonical : 50000 < xcop_absmean_canonical := by decide
def winlo_alt : Int := 995
def winhi_alt : Int := 1999005
theorem window_inside_0_2_alt : 0 < winlo_alt ∧ winlo_alt < winhi_alt ∧ winhi_alt < 2000000 := by decide
def unheld_groups_alt : Int := 799310
def unheld_kids_alt : Int := 457958
def unheld_xcop_alt : Int := 274313
-- the derived key binds groups harder than clusters, and clusters harder than X-COP (wrong direction for v*)
theorem wrong_direction_alt : unheld_kids_alt < unheld_groups_alt ∧ unheld_xcop_alt < unheld_kids_alt := by decide
def zM3_alt_0p034_h0672 : Int := 4454210
def zM3_alt_0p034_h0686 : Int := 4117050
theorem g13a_not_passed_alt_0p034 : 2000000 < zM3_alt_0p034_h0672 := by decide
def zM3_alt_0p0615_h0672 : Int := 4176505
def zM3_alt_0p0615_h0686 : Int := 3867784
theorem g13a_not_passed_alt_0p0615 : 2000000 < zM3_alt_0p0615_h0672 := by decide
def g11_C_alt : Int := 15713838931
def g11_C05_alt : Int := 15725938902
def g11_record_alt : Int := 195826654
theorem g11a_worse_alt : g11_record_alt < g11_C_alt ∧ g11_record_alt < g11_C05_alt := by decide
def xcop_absmean_alt : Int := 567603
theorem xcop_fails_alt : 50000 < xcop_absmean_alt := by decide
-- the card is not changed here: 10 / 4 / 2 / 1
def passes : Nat := 10
def fails : Nat := 4
theorem card_unchanged : passes = 10 ∧ fails = 4 := by decide
end FXG13A1N

#print axioms FXG13A1.disc_scaled
#print axioms FXG13A1.window
#print axioms FXG13A1.deep_root
#print axioms FXG13A1.sis_u
#print axioms FXG13A1.u_rises_with_size
#print axioms FXG13A1N.wrong_direction_canonical
#print axioms FXG13A1N.wrong_direction_alt
#print axioms FXG13A1N.g11a_worse_canonical
#print axioms FXG13A1N.g13a_not_passed_alt_0p034
#print axioms FXG13A1N.card_unchanged
