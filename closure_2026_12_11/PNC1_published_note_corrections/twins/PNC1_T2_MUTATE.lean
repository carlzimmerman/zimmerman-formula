import PNC1_NonVacuity

/-! PNC1 twin or control. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/

open Set ELV1.FRW DRV1

/-- T2: N2 without 0 < n(0); must fail -/
theorem t2 {G H0 X : ℝ} (B : Background G H0 X) (hG : 0 < G) (hX : 0 < 1 + X) (hρ : 0 ≤ B.ρL) : False :=
  PNC1.background_no_matter B hG hX (by assumption) hρ
