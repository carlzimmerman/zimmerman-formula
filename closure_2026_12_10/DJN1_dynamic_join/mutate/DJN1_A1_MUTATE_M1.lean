import DJN1_A1

/-! DJN1 A1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 DJN1A1 Filter Topology

/-- A1-M1 (planted): the clock charge is conserved although m'(theta) != 0 and S != 0 -/
theorem A1M1_charge_conserved {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
    (hW : ∀ p, HasDerivAt W (W1 p) p) (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hr : ELrho (Lm K m W) f t x = 0) (hth : ELth (Lm K m W) f t x = 0)
    (hm1x : m1 (f.theta t x) ≠ 0) (hS : S f t x ≠ 0) :
    FPC1A6.dt (N f) t x + FPC1A6.dx (Jf f) t x = 0 := by
  rw [charge_source hm hm1 hW K hK h t x hr hth]
  ring
