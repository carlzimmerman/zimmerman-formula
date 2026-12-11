import DRV1.MassShift
open DRV1.MS
-- MUTATE M2 (predicted FAIL): unboundedness claimed INSIDE the window (m2 < mu lambda_1)
example {n : ℕ} (B : SOB1.Box n) {μ m2 : ℝ} (hlt : m2 < μ * B.lmin) (ρ : B.L2Q) (C : ℝ) :
    ∃ a, Esh (Phi0 μ) B.U m2 (load B ρ) a < C :=
  box_unbounded B hlt ρ C
