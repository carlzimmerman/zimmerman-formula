import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.GL

variable {n : ℕ}

open SOB1 (Pt Vec Box Coef)
open ELV1.D3 (pdi IsTestU)

theorem exists_weak_local_twin (hPW : PoincareWirtinger n) (D : Data n)
    (hRw : Integrable (fun x => ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)))
    (hw : ∀ᵐ x, 0 < wt D.κ D.K.a0 (D.g x)) :
    ∃ G : Pt n → Vec n, (∀ k, MemLp G 2 (volume.restrict (Om k))) ∧
      (∀ k, ∃ u : Pt n → ℝ, IsH1 (Om k) u G) ∧
      ∀ φ : Pt n → ℝ, ContDiff ℝ 1 φ → HasCompactSupport φ →
        Integrable (fun x => inner ℝ (D.T x (G x)) (Box.gradVec φ x)) ∧
        ∫ x, inner ℝ (D.T x (G x)) (Box.gradVec φ x) = ∫ x, inner ℝ (D.R x) (Box.gradVec φ x) := by
  obtain ⟨L⟩ := D.exists_lim hRw hw
  have hS : ∀ k, Strong D L k := fun k => (exists_strong hPW D hRw hw L k).some
  have hall : ∀ᵐ x, D.T x (L.G x) = L.χ x := by
    have h := ae_all_iff.2 fun k => L.minty_cube hRw hw (hS k)
    filter_upwards [h] with x hx
    obtain ⟨k, hk⟩ := exists_nat_gt ‖x‖
    exact hx k (by
      show x ∈ Metric.ball 0 ((k : ℝ) + 1)
      rw [Metric.mem_ball, dist_zero_right]; linarith)
  refine ⟨L.G, fun k => L.G_Om k, fun k => ⟨(hS k).u, (L.isH1_lim (hS k)).mono (Om_mono (by omega))⟩,
    fun φ hφ hc => ?_⟩
  obtain ⟨k, hk⟩ := test_in_Om hc
  have hp := isH1c_test hφ hc hk
  have hae : (fun x => inner ℝ (D.T x (L.G x)) (Box.gradVec φ x)) =ᵐ[volume]
      fun x => inner ℝ (L.χ x) (Box.gradVec φ x) := by
    filter_upwards [hall] with x hx; rw [hx]
  refine ⟨(integrable_inner_L2 L.χ_L2 hp.2.1).congr hae.symm, ?_⟩
  rw [integral_congr_ae hae]
  exact L.limit_EL hp

end SOB1.GL
