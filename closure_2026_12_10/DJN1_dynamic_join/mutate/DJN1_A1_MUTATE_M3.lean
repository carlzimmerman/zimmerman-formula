import DJN1_A1

/-! DJN1 A1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 DJN1A1 Filter Topology

/-- A1-M3 (planted): T4 with the phantom self-term (-K P_x) dropped, for W'' != K -/
theorem A1M3_no_self_term {m m1 W W1 W2 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
    (hW : ∀ p, HasDerivAt W (W1 p) p) (hW1 : ∀ p, HasDerivAt W1 (W2 p) p) (K : ℝ) (hK : K ≠ 0)
    {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lm K m W) f t y = 0) (hPhi : ELPhi (Lm K m W) f t x = 0)
    (hW2 : W2 (f.P t x) ≠ K) :
    FPC1A6.dx (fun t x => FPC1A6.dt (vel f) t x + vel f t x * FPC1A6.dx (vel f) t x) t x
      = -K * (f.rhob t x + f.rho t x) + W2 (f.P t x) * FPC1A6.dx f.P t x := by
  rw [eom hm hm1 hW hW1 K hK h t x hP hPhi]
  ring
