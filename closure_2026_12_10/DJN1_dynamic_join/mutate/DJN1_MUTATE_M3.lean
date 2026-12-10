import DJN1

/-! DJN1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 Filter Topology

/-- M3 (planted): a held open set (v = 0, EL_theta on shell) whose charge changes in time -/
theorem M3_held_charge_changes {W W1 : ℝ → ℝ} (hW : ∀ p, HasDerivAt W (W1 p) p) (K mu G : ℝ)
    {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    (hv : ∀ p ∈ U, vel f p.1 p.2 = 0) (hth : ∀ p ∈ U, ELth (Lrec K mu G W) f p.1 p.2 = 0)
    (p : ℝ × ℝ) (hpU : p ∈ U) : FPC1A6.dt (N f) p.1 p.2 ≠ 0 := by
  exact held_charge_frozen hW K mu G h hU hv hth p hpU
