import FPC1_A5
/-! FPC1 addendum A5 MUTATE twin (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. The reduction (A) -> L_static (QX17, JOINTS J3) is cited,
not formalised; the Lean starts at L_static. -/

/-! A5-M1: the mass term with the Yukawa sign (- mu_K^2 (Phi + C)) claimed as the EL of this functional.
The proof is the proof of `FPC1A5.ELsph_iff` with the sign flipped; it must not close. -/

open FPC1A5 DRV1

theorem A5_M1_yukawa_sign {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (μK C Λ : ℝ) (ρ φ : ℝ → ℝ) (r : ℝ) :
    ELsph a0 K μK C Λ ρ φ r = 0 ↔
      deriv (fun s => s ^ 2 * (muB (|deriv φ s| / a0) * deriv φ s)) r - r ^ 2 * (μK ^ 2 * (φ r + C))
        = K * (r ^ 2 * ρ r) := by
  rw [ELsph_eq ha hK]
  constructor
  · intro h
    have := (mul_eq_zero.1 h).resolve_left (by positivity)
    linarith
  · intro h
    rw [show deriv (fun s => s ^ 2 * (muB (|deriv φ s| / a0) * deriv φ s)) r + r ^ 2 * (μK ^ 2 * (φ r + C))
      - K * (r ^ 2 * ρ r) = 0 by linarith]; ring
