import DRV1.FormBMass
open DRV1.FBM
-- MUTATE M2 (predicted FAIL): exactly one minimiser at rho = 0 inside the window (false by formB_mass_not_unique)
example {n : ℕ} (B : SOB1.Box n) (K : SOB1.Coef) {m : ℝ} (hm : 0 < m) (hwin : m < kap K * B.lmin) :
    ∃! u, ∀ b, Em B K m 0 u ≤ Em B K m 0 b := by
  obtain ⟨a, ha⟩ := formB_mass_exists B K hm.le hwin 0
  exact ⟨a, ha, fun v hv => by assumption⟩
