import CTS1

/-! CTS1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 DJN1A1 Filter Topology

/-- M1 (planted): the Helmholtz relation with the wrong sign, S_xx + m(theta) S = K N, attempted with the true proof -/
theorem M1_helmholtz_wrong_sign {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
    (hW : ∀ p, HasDerivAt W (W1 p) p) (K : ℝ) (hlin : ∀ p, W1 p = K * p) {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lm K m W) f t y = 0) (hr : ELrho (Lm K m W) f t x = 0) :
    FPC1A6.dx (FPC1A6.dx (S f)) t x + m (f.theta t x) * S f t x = K * N f t x := by
  rw [CTS1.Sxx_linear hm hm1 hW K hlin h t x hP]
  rw [EL_rho_m hm hm1 hW] at hr
  have e : K * f.rho t x / m (f.theta t x) = -S f t x := by linarith
  rw [div_eq_iff (hm _)] at e
  simp only [N]
  linear_combination -e
