import FPC1_A5
/-! FPC1 addendum A5 MUTATE twin (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. The reduction (A) -> L_static (QX17, JOINTS J3) is cited,
not formalised; the Lean starts at L_static. -/

/-! A5-M3: mu = x/(1+x)^2 claimed as the action's mu (the derivative of the gradient part of L_static).
The proof is `Lgrad_hasDeriv_pos` with the wrong mu; it must not close. -/

open FPC1A5 DRV1

theorem A5_M3_wrong_mu {a0 K p : ℝ} (ha : 0 < a0) (hK : 0 < K) (hp : 0 < p) :
    HasDerivAt (Lgrad a0 K) (-(1 / K) * ((p / a0) / (1 + p / a0) ^ 2 * p)) p := by
  have h := Lgrad_hasDeriv ha hK p
  rw [abs_of_pos hp] at h
  unfold muB at h
  refine h.congr_deriv ?_
  have : 0 < a0 + p := by positivity
  field_simp
  ring
