import QW5ShortTimeGreen

/-!
# Twin T1 — the Green kernel with the SIGN FLIPPED (must FAIL on content)

Lane QW5_SHORTTIME. The printed `+2 C_u/u` carrier form (QW5_CHAIN5 D1) has the kernel
`(s^3 - u^3)/(3 s^2)`; the lane's refined form has `G(u,s) = (u^3 - s^3)/(3 s^2)`. At `(u,s) = (2,1)`
the true value is `7/3`, the flipped one `-7/3`. This twin asserts the flipped value.
-/

namespace QW5ShortTime

theorem twin_kernel_sign : greenKernel 2 1 = -7 / 3 := by
  norm_num [greenKernel]

end QW5ShortTime

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
