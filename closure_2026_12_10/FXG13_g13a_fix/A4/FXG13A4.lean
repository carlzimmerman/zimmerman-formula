import Mathlib

namespace FXG13A4

/-- the lock gives S_x = -(K/m) rho_x: S_x drives the cold inward (S_x < 0) exactly where the carrier rises outward. -/
theorem inward_drive_iff (K m ρx Sx : ℝ) (hK : 0 < K) (hm : 0 < m) (h : Sx = -(K / m) * ρx) :
    Sx < 0 ↔ 0 < ρx := by
  have hc : 0 < K / m := div_pos hK hm
  rw [h]; constructor
  · intro h1; by_contra h2; rw [not_lt] at h2; nlinarith [mul_nonpos_of_nonneg_of_nonpos hc.le h2]
  · intro h1; nlinarith [mul_pos hc h1]

/-- held zone (rho_x = -(m/K) Phi_x, Phi_x >= 0): S_x = Phi_x >= 0, no inward drive. -/
theorem held_no_inward_drive (K m ρx Φx Sx : ℝ) (hK : 0 < K) (hm : 0 < m)
    (hρ : ρx = -(m / K) * Φx) (hΦ : 0 ≤ Φx) (hS : Sx = -(K / m) * ρx) : 0 ≤ Sx := by
  have e : Sx = Φx := by rw [hS, hρ]; field_simp
  rw [e]; exact hΦ

/-- a_c - g = S_x (FDP1 A1 bernoulli) with S_x >= 0: the cold never falls faster than free fall. -/
theorem push_slows_infall (ac g Sx : ℝ) (hb : ac - g = Sx) (hS : 0 ≤ Sx) : g ≤ ac := by linarith

/-- enclosed cold charge at a fixed radius R grows iff the cold flows inward there (dC/dt = -4 pi R^2 N v). -/
theorem gain_iff_inflow (R N v dC : ℝ) (hR : 0 < R) (hN : 0 < N) (h : dC = -(4 * Real.pi * R ^ 2 * N) * v) :
    0 < dC ↔ v < 0 := by
  have hc : 0 < 4 * Real.pi * R ^ 2 * N := by positivity
  rw [h]; constructor
  · intro h1; by_contra h2; rw [not_lt] at h2; nlinarith [mul_nonneg hc.le h2]
  · intro h1; nlinarith [mul_pos hc (neg_pos.mpr h1)]

/-- the push is a Gamma = 2 pressure on the carrier: rho a_S = -dP/dx with P = (K / 2m) rho^2. -/
theorem push_is_gamma2_pressure (K m ρ ρx : ℝ) (hm : m ≠ 0) :
    ρ * (-(K / m) * ρx) = -((K / (2 * m)) * (2 * ρ * ρx)) := by
  field_simp

end FXG13A4

namespace FXG13A4N

/-- words: 0 TRANSIENT REACHES U-SHAPE, 1 FALLS SHORT, 2 NOT DECIDED -/
def word (reach anyInvalid : Bool) : Nat := if reach then 0 else if anyInvalid then 2 else 1
theorem word_canonical : word false true = 2 := by decide
/-- canonical: best lift (median of five, per mille of C_tot) -72 / -26 at 1.42 / 3.0 Mpc, below the needed 439 / 269 -/
theorem short_canonical : (-72 : Int) < 439 ∧ (-26 : Int) < 269 := by decide
theorem word_alt : word false true = 2 := by decide
/-- alt: best lift (median of five, per mille of C_tot) -64 / -29 at 1.42 / 3.0 Mpc, below the needed 433 / 263 -/
theorem short_alt : (-64 : Int) < 433 ∧ (-29 : Int) < 263 := by decide
theorem card_unchanged : (10 : Nat) + 4 + 2 + 1 = 17 := by decide

end FXG13A4N

#print axioms FXG13A4.inward_drive_iff
#print axioms FXG13A4.held_no_inward_drive
#print axioms FXG13A4.push_slows_infall
#print axioms FXG13A4.gain_iff_inflow
#print axioms FXG13A4.push_is_gamma2_pressure
#print axioms FXG13A4N.word_canonical
#print axioms FXG13A4N.word_alt
#print axioms FXG13A4N.short_canonical
#print axioms FXG13A4N.short_alt
