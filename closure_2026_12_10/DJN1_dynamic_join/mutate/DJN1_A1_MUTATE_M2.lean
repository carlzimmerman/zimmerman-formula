import DJN1_A1

/-! DJN1 A1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 DJN1A1 Filter Topology

/-- A1-M2 (planted): the energy law with the baryon work term dropped, while rho_b changes -/
theorem A1M2_no_baryon_work {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
    (hW : ∀ p, HasDerivAt W (W1 p) p) (K : ℝ) {f : Fld} (h : SmF f) (hb : FPC1A6.Sm f.rhob) (t x : ℝ)
    (e1 : ELth (Lm K m W) f t x = 0) (e2 : ELrho (Lm K m W) f t x = 0) (e3 : ELP (Lm K m W) f t x = 0)
    (e4 : ELPhi (Lm K m W) f t x = 0) (hrb : FPC1A6.dt f.rhob t x ≠ 0) :
    FPC1A6.dt (Hd K m W f) t x + FPC1A6.dx (Fd K f) t x = 0 := by
  rw [energy_on_shell hm hm1 hW K h hb t x e1 e2 e3 e4]
  ring
