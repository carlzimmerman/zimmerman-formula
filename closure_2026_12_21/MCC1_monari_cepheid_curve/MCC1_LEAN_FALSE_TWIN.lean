import Mathlib
/-! False twins: each must fail. -/
theorem twin_V20_alt_excluded {v s : ℝ} (hv : v = 217.9) (hs : s = 2.8) : 3 * s ≤ v - 212.01 := by
  subst hv hs; norm_num
theorem twin_Vc_halo_excluded {v s : ℝ} (hv : v = 230.8) (hs : s = 1.1) : 3 * s ≤ 233.91 - v := by
  subst hv hs; norm_num
