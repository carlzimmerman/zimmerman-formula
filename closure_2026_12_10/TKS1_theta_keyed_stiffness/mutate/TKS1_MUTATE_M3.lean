import TKS1

/-! TKS1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 TKS1 Filter Topology
open FPC1A6 (dt dx)
open scoped ContDiff

/-- M3 (planted): L5(b) replaced by a bound: one M bounds the rate for every k -/
theorem M3_rate_bounded (D Nb l2 : ℝ) (hD : 0 < D) (hNb : 0 < Nb) (hl : 0 < l2) :
    ∃ M : ℝ, ∀ k : ℝ, Real.sqrt (D * (l2 * k ^ 2 - Nb)) ≤ M := by
  refine ⟨Real.sqrt (D * (l2 * 0 ^ 2 - Nb)), fun k => ?_⟩
  exact Real.sqrt_le_sqrt (by nlinarith [sq_nonneg k])
