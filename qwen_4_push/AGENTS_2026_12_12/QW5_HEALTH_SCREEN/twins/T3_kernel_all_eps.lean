import QW5HS_HealthScreen
import Mathlib.Tactic

/-! T3 — twin of L4 (FROZEN_CRITERIA section 6). MUTATION: the zero mode `(-omega, k, 0)` claimed at
eps = 1 instead of eps = 0. At eps = 1 the first row gives `-2 r k^2 omega`, which is not identically 0
(K5, and `elim_coeffs` L6: M00 = 2 alpha k^2 does not vanish). This must NOT compile. -/

noncomputable section

namespace TwinT3kernel

open DRV1 QW5HS

theorem twin_kernel_all_eps (k om r : ℝ) :
    (∑ j : Fin 3, km1M 1 k om r 0 j * kerVec om k j = 0) ∧
    (∑ j : Fin 3, km1M 1 k om r 1 j * kerVec om k j = 0) ∧
    (∑ j : Fin 3, km1M 1 k om r 2 j * kerVec om k j = 0) := by
  refine ⟨?_, ?_, ?_⟩ <;> simp [Fin.sum_univ_three, km1M, kerVec] <;> ring

end TwinT3kernel
