import CTS1

/-! CTS1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

/-- M3 (planted): lam = 1 at c = 0 -/
theorem M3_lam_one_at_c0 (fb fc : ℝ) (hb : 0 < fb) (hc : 0 < fc) (hsum : fb + fc = 1) :
    CTS1.lamRoot fb fc 0 = 1 := by
  rw [(CTS1.growth_root hb hc hsum le_rfl zero_le_one).2.2.2]
