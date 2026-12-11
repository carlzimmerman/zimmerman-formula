import CTS1

/-! CTS1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

/-- M2 (planted): the cold share exceeds 1 -/
theorem M2_share_gt_one (m k : ℝ) (hm : 0 < m) : m / (k ^ 2 + m) > 1 := by
  have h := (CTS1.shares m k hm).2.2.1
  linarith
