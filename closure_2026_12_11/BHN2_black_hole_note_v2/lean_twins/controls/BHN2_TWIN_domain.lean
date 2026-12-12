import HIL1_SdS

/-! BHN2 Lean twin control: the statement as the note states it (the twin BHN2_TWIN_domain.lean with its mutation undone).
It must compile. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open BHS1.A5 BHS1.A6 HIL1

theorem bhn2_twin_domain {s M Lam : ℝ} {x : X} (hx : x ∈ D6 (US M Lam)) (m n : Fin 4) :
    EinG (giS s M Lam) Lam m n x = Ein (vS s M Lam) Lam m n x :=
  EinG_sds hx m n
