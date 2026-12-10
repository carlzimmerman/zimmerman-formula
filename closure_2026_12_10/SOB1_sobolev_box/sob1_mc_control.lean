import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n) (K : Coef)

theorem Phi0_lower_twin (y : B.Y) :
    K.c / K.a0 ^ 2 / 2 * ‖y‖ ^ 2 - 2 * K.c * B.μ.real univ ≤ B.Phi0 K y := by
  unfold Phi0
  have hi : Integrable (fun x => K.c / K.a0 ^ 2 * ‖y x‖ ^ 2 / 2 - 2 * K.c) B.μ :=
    (((B.integrable_normsq y).const_mul (K.c / K.a0 ^ 2)).div_const 2).sub (integrable_const _)
  have h := integral_mono hi (B.Pf_comp_integrable K y) fun x => K.Pf_ge (y x)
  rw [integral_sub (((B.integrable_normsq y).const_mul _).div_const 2) (integrable_const _),
    integral_div, integral_const_mul, ← B.norm_sq_eq_integral, integral_const, smul_eq_mul] at h
  linarith

end Box

end SOB1
