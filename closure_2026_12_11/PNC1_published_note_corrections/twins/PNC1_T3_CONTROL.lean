import PNC1_NonVacuity

/-! PNC1 twin or control. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/

open Set ELV1.FRW DRV1

/-- control of T3: n(0) = 1; must compile -/
theorem t3 : ∃ tb : ℝ, tb < 0 ∧ ∃ E : FPC1A13.EinsteinFRWOn (Ioi tb) 1 1 (541 / 100), E.n 0 = 1 ∧ E.ρL 0 = 1 := by
  obtain ⟨tb, htb, E, hn0, hρ0, -⟩ := PNC1.interval_matter_member
  exact ⟨tb, htb, E, hn0, hρ0⟩
