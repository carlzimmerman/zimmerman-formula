import Mathlib

namespace FXG13A5

/-- n = 1 hydrostatic carrier: s(r) = sin(mu r) has s' = mu cos(mu r) and s'' = -mu^2 s, so r rho = A sin(mu r)
solves (r rho)'' = -mu^2 (r rho). -/
theorem helmholtz_core (μ x : ℝ) :
    HasDerivAt (fun y => Real.sin (μ * y)) (μ * Real.cos (μ * x)) x ∧
    HasDerivAt (fun y => μ * Real.cos (μ * y)) ((μ ^ 2) * Real.sin (μ * x)) x := by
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

#print axioms FXG13A5.helmholtz_core
