import TKS1

/-! TKS1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 TKS1 Filter Topology
open FPC1A6 (dt dx)
open scoped ContDiff

/-- M1 (planted): L2 with the flux term dropped (plain conservation), attempted from the true charge law -/
theorem M1_no_flux {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
    (hW : ∀ p, HasDerivAt W (W1 p) p) (hmc : ContDiff ℝ ∞ m) (hm1c : ContDiff ℝ ∞ m1)
    (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hr : ∀ᶠ y in 𝓝 x, ELrho (Lq K m W) f t y = 0) (hth : ELth (Lq K m W) f t x = 0) :
    dt (N f) t x + dx (Jf f) t x = 0 := by
  have e := charge_flux_q hm hm1 hW hmc hm1c K hK h t x hr hth
  linarith
