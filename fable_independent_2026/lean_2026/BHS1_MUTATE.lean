import BHS1

/-! BHS1 MUTATE twin: wrong-sign / wrong-place statements, each attacked with the tactic that proves the true one.
Every theorem here must FAIL; `lake env lean BHS1_MUTATE.lean` must exit 1. -/

namespace BHS1M
open BHS1

-- M3a: Hamiltonian constraint with the wrong sign of Lambda
theorem m_hamiltonian (M L r : ℝ) (hr : r ≠ 0) : r * fp M L r + f M L r - 1 - L * r ^ 2 = 0 := by
  unfold f fp; field_simp; ring

-- M3b: Painleve clock without the 1/f (h' = sqrt(1 - f)): Q^2 = 1 claimed
theorem m_pg (F : ℝ) (hF : F ≠ 0) (h1 : 0 ≤ 1 - F) : 1 / F - F * (Real.sqrt (1 - F)) ^ 2 = 1 := by
  rw [Real.sq_sqrt h1]; field_simp; ring

-- M3c: sound horizon at 2M c^2
theorem m_sound (M c : ℝ) (hM : M ≠ 0) (hc : c ≠ 0) : f M 0 (2 * M * c ^ 2) = 1 - c ^ 2 := by
  unfold f; field_simp; ring

-- M3d: photon sphere at 2M
theorem m_photon (M : ℝ) : 3 * (2 * M) ^ 2 * (2 * M - 2 * M) - (2 * M) ^ 3 = 0 := by ring

-- M3e: held clock strong field adds at least a0 (wrong: strictly less)
theorem m_strong (y : ℝ) (hy : 0 < y) : 1 ≤ y * (nuB y - 1) := by
  unfold nuB; nlinarith [Real.sqrt_nonneg (1 / 4 + 1 / y)]

-- M3f: K1 with the wrong sign of r_u in e
theorem m_k1 (r r0 ru : ℝ) (hr : r ≠ 0) :
    (-(1 - r0 / (2 * r))) ^ 2 - (1 - r0 / r + ru * (ru + r0) / r ^ 2) - ((r0 / 2 + ru) / r) ^ 2 = 0 := by
  field_simp; ring

end BHS1M
