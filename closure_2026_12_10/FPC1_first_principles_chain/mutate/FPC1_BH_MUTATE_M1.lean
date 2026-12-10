import FPC1_BH
/-! FPC1 A8 (BH) MUTATE twin B-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

B-M1: the photon sphere planted at r = 2M instead of 3M. The statement is `photon_crit`'s with 3 * m replaced by
2 * m, and the proof is `photon_crit`'s proof with the same replacement; it must not close. -/

open Filter Topology Set FPC1BH

theorem BM1_photon_sphere_at_2M {P : FPC1Closed.ClosedPremises} (B : BHPremises P) (hΛ : B.Λ = 0) (r : ℝ)
    (hr : 2 * B.m < r) :
    HasDerivAt B.bsq (r ^ 2 * (2 * r - 6 * B.m) / (r - 2 * B.m) ^ 2) r ∧
      (r ^ 2 * (2 * r - 6 * B.m) / (r - 2 * B.m) ^ 2 = 0 ↔ r = 2 * B.m) := by
  have hm := B.m_pos
  have hne : r - 2 * B.m ≠ 0 := by linarith
  have hr0 : r ≠ 0 := by linarith
  refine ⟨(B.photon_crit hΛ r hr).1, ?_⟩
  rw [div_eq_zero_iff]
  constructor
  · rintro (h | h)
    · rcases mul_eq_zero.1 h with h' | h'
      · exact absurd (pow_eq_zero_iff (n := 2) (by norm_num) |>.1 h') hr0
      · linarith
    · exact absurd (pow_eq_zero_iff (n := 2) (by norm_num) |>.1 h) hne
  · intro h; left; rw [h]; ring
