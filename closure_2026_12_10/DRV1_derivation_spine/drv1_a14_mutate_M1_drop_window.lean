import DRV1.FormBMass
open DRV1.FBM
-- MUTATE M1 (predicted FAIL): form B existence with the mass term, window hypothesis dropped
example {n : ℕ} (B : SOB1.Box n) (K : SOB1.Coef) {m : ℝ} (hm : 0 ≤ m) (ρ : B.L2Q) :
    ∃ a, ∀ b, Em B K m ρ a ≤ Em B K m ρ b :=
  formB_mass_exists B K hm (by assumption) ρ
