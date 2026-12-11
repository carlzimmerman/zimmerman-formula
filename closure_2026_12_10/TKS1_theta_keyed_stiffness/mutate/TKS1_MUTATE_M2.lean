import TKS1

/-! TKS1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 TKS1 Filter Topology
open FPC1A6 (dt dx)
open scoped ContDiff

/-- M2 (planted): L3 concluding (S^2)_xx = 0 with no factor m'(0), attempted from the true L3 -/
theorem M2_no_factor {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
    (hW : ∀ p, HasDerivAt W (W1 p) p) (hmc : ContDiff ℝ ∞ m) (hm1c : ContDiff ℝ ∞ m1)
    (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    {t x : ℝ} (hp : (t, x) ∈ U) (hv : ∀ q ∈ U, dx f.theta q.1 q.2 = 0)
    (hr : ∀ q ∈ U, ELrho (Lq K m W) f q.1 q.2 = 0) (hNt : dt (N f) t x = 0)
    (hth : ELth (Lq K m W) f t x = 0) :
    dx (dx (fun t x => S f t x ^ 2)) t x = 0 := by
  have e := static_needs_flat hm hm1 hW hmc hm1c K hK h hU hp hv hr hNt hth
  linarith
