import DRV1.Spine
/-! FPC1 A1 MUTATE A1-M3 (must FAIL to compile): lensing claimed WITHOUT the no-slip hypothesis (P12): any dPhi
    gives (dPhi + g)/2 = the law's g. The proof script is DRV1's (`lensing_accel_is_law` after `StaticSphere.law`)
    with the no-slip rewrite removed. Information only. -/
open DRV1
theorem FPC1_A1_M3_false {G a0 : ℝ} (S : StaticSphere G a0) (hG : 0 < G) (ha : 0 < a0) {r : ℝ} (hr : 0 < r)
    (dΦ : ℝ) : (dΦ + S.g r) / 2 = nuB (S.gN r / a0) * S.gN r := by
  rw [S.law hG ha r hr]; ring
