import FLK1

/-! FLK1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open FLK1 Set

/-- M4 (planted): F4 concluding 0 < m2 (theta_e t) at every t of [t1, t2], attempted from F4 -/
theorem M4_always_in_band (m m1 m2 : ℝ → ℝ) (hm : ∀ x, HasDerivAt m (m1 x) x)
    (hm1 : ∀ x, HasDerivAt m1 (m2 x) x) {a θ1 : ℝ} (h0 : m1 a = 0) (ha : a < θ1)
    (hrise : m a < m θ1) (θe : ℝ → ℝ) {t1 t2 : ℝ} (ht : t1 < t2)
    (hcont : ContinuousOn θe (Icc t1 t2)) (hstart : θ1 ≤ θe t1) (hend : θe t2 ≤ a) :
    ∀ t ∈ Icc t1 t2, 0 < m2 (θe t) := by
  intro t ht'
  obtain ⟨s, hs1, hs2, hs⟩ :=
    held_zone_crossed_band m m1 m2 hm hm1 h0 ha hrise θe ht hcont hstart hend
  linarith
