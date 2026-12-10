import DJN1

/-! DJN1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 Filter Topology

/-- M1 (planted): the dynamic lock with the opposite sign, rho_x = +(mu^2/K) S_x -/
theorem M1_lock_opposite_sign {W W1 : ℝ → ℝ} (hW : ∀ p, HasDerivAt W (W1 p) p) (K mu G : ℝ) (hmu : mu ≠ 0)
    (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ) (hsh : ∀ᶠ y in 𝓝 x, ELrho (Lrec K mu G W) f t y = 0) :
    FPC1A6.dx f.rho t x = (mu ^ 2 / K) * FPC1A6.dx (S f) t x := by
  rw [lock_grad hW K mu G hmu hK h t x hsh]
  ring
