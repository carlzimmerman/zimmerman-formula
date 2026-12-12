import PNC1_NonVacuity

/-! PNC1 twin or control. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/

open Set ELV1.FRW DRV1

/-- T1: N1 without 0 < rho_m(0) (de Sitter is then a member); must fail -/
theorem t1 {a a' a'' ρL ρL' ρm ρm' : ℝ → ℝ} (ha : ∀ t, 0 < a t)
    (hda : ∀ t, HasDerivAt a (a' t) t) (hda' : ∀ t, HasDerivAt a' (a'' t) t)
    (hρL : ∀ t, HasDerivAt ρL (ρL' t) t) (hρm : ∀ t, HasDerivAt ρm (ρm' t) t) {k : ℝ} (hk : k ≠ 0)
    (hE : ∀ y μ ν, Gup a y μ ν =
      k * TT a (fun t => ρL t + ρm t) (fun t => -ρL t + (fun _ => (0 : ℝ)) t) (y 0) μ ν)
    (hm : ∀ x ν, divT a ρm (fun _ => (0 : ℝ)) x ν = 0)
    (hρL0 : 0 ≤ ρL 0) : False :=
  PNC1.bianchi_route_no_dust ha hda hda' hρL hρm hk hE hm (by assumption) hρL0
