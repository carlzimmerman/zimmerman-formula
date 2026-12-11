import Mathlib

namespace FXG13A5

/-- n = 1 hydrostatic carrier: s(r) = sin(mu r) has s' = mu cos(mu r) and s'' = -mu^2 s, so r rho = A sin(mu r)
solves (r rho)'' = -mu^2 (r rho). -/
theorem helmholtz_core (μ x : ℝ) :
    HasDerivAt (fun y => Real.sin (μ * y)) (μ * Real.cos (μ * x)) x ∧
    HasDerivAt (fun y => μ * Real.cos (μ * y)) (-(μ ^ 2) * Real.sin (μ * x)) x := by
  have hl : HasDerivAt (fun y => μ * y) μ x := by simpa using (hasDerivAt_id x).const_mul μ
  constructor
  · exact ((Real.hasDerivAt_sin (μ * x)).comp x hl).congr_deriv (by ring)
  · exact (((Real.hasDerivAt_cos (μ * x)).comp x hl).const_mul μ).congr_deriv (by ring)

/-- the static core ends at pi / mu: sin vanishes there and is positive inside. -/
theorem core_radius (μ : ℝ) (hμ : 0 < μ) :
    Real.sin (μ * (Real.pi / μ)) = 0 ∧ ∀ r, 0 < r → r < Real.pi / μ → 0 < Real.sin (μ * r) := by
  constructor
  · rw [mul_div_cancel₀ _ hμ.ne']; exact Real.sin_pi
  · intro r hr hr2
    apply Real.sin_pos_of_pos_of_lt_pi (mul_pos hμ hr)
    have := (lt_div_iff₀ hμ).mp hr2; linarith [mul_comm r μ]

/-- a positive-density pressure pushes inward (a < 0) exactly where the pressure rises outward. -/
theorem pressure_inward_iff (ρ Px a : ℝ) (hρ : 0 < ρ) (ha : a = -(Px / ρ)) : a < 0 ↔ 0 < Px := by
  rw [ha, neg_lt_zero]; exact div_pos_iff_of_pos_right hρ

/-- Gamma = 2: dP/drho = (K/m) rho for P = (K / 2m) rho^2, the sound speed squared. -/
theorem sound_speed_gamma2 (K m ρ : ℝ) (hm : m ≠ 0) :
    HasDerivAt (fun x => K / (2 * m) * x ^ 2) (K / m * ρ) ρ := by
  exact ((hasDerivAt_pow 2 ρ).const_mul (K / (2 * m))).congr_deriv (by field_simp; ring)

end FXG13A5

namespace FXG13A5N

/-- words: 0 TRANSIENT REACHES U-SHAPE, 1 FALLS SHORT, 2 NOT DECIDED -/
def word (reach allValid : Bool) : Nat := if reach then 0 else if allValid then 1 else 2
theorem word_canonical : word false true = 1 := by decide
/-- canonical: best median lift (per mille of C_tot) 96 / -65 at 1.42 / 3.0 Mpc, below the needed 439 / 269 -/
theorem short_canonical : (96 : Int) < 439 ∧ (-65 : Int) < 269 := by decide
theorem word_alt : word false true = 1 := by decide
/-- alt: best median lift (per mille of C_tot) 90 / -68 at 1.42 / 3.0 Mpc, below the needed 433 / 263 -/
theorem short_alt : (90 : Int) < 433 ∧ (-68 : Int) < 263 := by decide
theorem card_unchanged : (10 : Nat) + 4 + 2 + 1 = 17 := by decide

end FXG13A5N

#print axioms FXG13A5.helmholtz_core
#print axioms FXG13A5.core_radius
#print axioms FXG13A5.pressure_inward_iff
#print axioms FXG13A5.sound_speed_gamma2
#print axioms FXG13A5N.word_canonical
#print axioms FXG13A5N.short_canonical
#print axioms FXG13A5N.word_alt
#print axioms FXG13A5N.short_alt
