import PNC1_NonVacuity

/-! PNC1 twin or control. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/

open Set ELV1.FRW DRV1

/-- control of T2: N2 as frozen; must compile -/
theorem c2 {G H0 X : ℝ} (B : Background G H0 X) (hG : 0 < G) (hX : 0 < 1 + X) (hn : 0 < B.n 0) (hρ : 0 ≤ B.ρL) : False :=
  PNC1.background_no_matter B hG hX (by assumption) hρ
