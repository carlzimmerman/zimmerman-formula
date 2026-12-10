import DJN1

/-! DJN1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 Filter Topology

/-- M2 (planted): the law on (W'(P) != 0) inside an open set where rho = 0, at mu != 0 -/
theorem M2_law_on_without_cold {W W1 : ℝ → ℝ} (hW : ∀ p, HasDerivAt W (W1 p) p) (K mu G : ℝ) (hmu : mu ≠ 0)
    {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    (hρ : ∀ p ∈ U, f.rho p.1 p.2 = 0) (hr : ∀ p ∈ U, ELrho (Lrec K mu G W) f p.1 p.2 = 0)
    (hp : ∀ p ∈ U, ELP (Lrec K mu G W) f p.1 p.2 = 0) (p : ℝ × ℝ) (hpU : p ∈ U) :
    W1 (f.P p.1 p.2) ≠ 0 := by
  exact (no_third_option hW K mu G h hU hρ hr hp p hpU).2.2.2
