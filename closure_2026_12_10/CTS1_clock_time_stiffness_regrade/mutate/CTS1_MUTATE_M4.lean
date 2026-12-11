import CTS1

/-! CTS1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 DJN1A1 Filter Topology

/-- M4 (planted): the clock's force is sourced by rho_b + N (N = rho + P_x) instead of rho_b + rho -/
theorem M4_force_from_N {m m1 W W1 W2 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
    (hW : ∀ p, HasDerivAt W (W1 p) p) (hW1 : ∀ p, HasDerivAt W1 (W2 p) p)
    (K : ℝ) (hK : K ≠ 0) (hlin : ∀ p, W1 p = K * p) {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lm K m W) f t y = 0) (hPhi : ELPhi (Lm K m W) f t x = 0) :
    FPC1A6.dx (fun t x => FPC1A6.dt (vel f) t x + vel f t x * FPC1A6.dx (vel f) t x) t x
      = -K * (f.rhob t x + N f t x) :=
  CTS1.clock_force_linear hm hm1 hW hW1 K hK hlin h t x hP hPhi
