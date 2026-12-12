import HIL1_SdS

/-! BHN2 Lean twin: the note's domain sentence for HIL1.EinG_sds with A5's set D (sin theta != 0) in place of D6 (sin theta > 0). It must FAIL: the cited theorem is stated on D6. The control (controls/BHN2_TWIN_domain.lean) is the same file with the mutation undone and
must compile. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open BHS1.A5 BHS1.A6 HIL1

theorem bhn2_twin_domain {s M Lam : ℝ} {x : X} (hx : x ∈ D (US M Lam)) (m n : Fin 4) :
    EinG (giS s M Lam) Lam m n x = Ein (vS s M Lam) Lam m n x :=
  EinG_sds hx m n
