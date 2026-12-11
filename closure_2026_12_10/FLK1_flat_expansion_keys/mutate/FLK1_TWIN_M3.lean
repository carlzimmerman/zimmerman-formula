import FLK1

/-! FLK1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open FLK1 Set

/-- M3 (planted): F2 replaced by a bound on the rate, attempted from F2 -/
theorem M3_rate_bounded (m2 : ℝ → ℝ) (K D Nb S θc : ℝ) (hK : 0 < K) (hD : 0 < D) (hNb : 0 < Nb)
    (hS : S ≠ 0) (h2 : 0 < m2 θc) :
    ∃ M : ℝ, ∀ k : ℝ, Real.sqrt (D * ((m2 θc * S ^ 2 / (2 * K)) * k ^ 2 - Nb)) ≤ M := by
  obtain ⟨k0, hk0⟩ := band_rate_unbounded m2 K D Nb S θc hK hD hNb hS h2 0
  refine ⟨Real.sqrt (D * ((m2 θc * S ^ 2 / (2 * K)) * k0 ^ 2 - Nb)), fun k => ?_⟩
  linarith [Real.sqrt_nonneg (D * ((m2 θc * S ^ 2 / (2 * K)) * k ^ 2 - Nb))]
