import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.GL

variable {α : Type*} [MeasurableSpace α] {ν : Measure α} {E : Type*} [NormedAddCommGroup E]
  [InnerProductSpace ℝ E]

theorem minty_local_twin {T : α → E → E} {Λ : ℝ} (hT : Nem ν T Λ)
    (hmono : ∀ x p q, 0 ≤ inner ℝ (T x p - T x q) (p - q)) {a χ : Lp E 2 ν} {an : ℕ → Lp E 2 ν}
    (hw : ∀ z, Tendsto (fun n => inner ℝ (an n) z) atTop (𝓝 (inner ℝ a z)))
    (hTw : ∀ z, Tendsto (fun n => inner ℝ (hT.op (an n)) z) atTop (𝓝 (inner ℝ χ z)))
    (hlim : Tendsto (fun n => inner ℝ (hT.op (an n)) (an n)) atTop (𝓝 (inner ℝ χ a))) :
    (fun x => T x (a x)) =ᵐ[ν] χ := by
  have hline : ∀ w : Lp E 2 ν, ContinuousAt (fun t : ℝ => hT.op (a - t • w)) 0 := by
    intro w
    have hc : Continuous fun t : ℝ => a - t • w := continuous_const.sub (continuous_id.smul continuous_const)
    have hL : LipschitzWith (Real.toNNReal Λ) hT.op := LipschitzWith.of_dist_le_mul fun f g => by
      rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hT.nonneg]; exact hT.op_lip f g
    exact (hL.continuous.comp hc).continuousAt
  have h := SOB1.EX.minty_trick (T := hT.op) (fun u v => hT.op_mono hmono u v) hline hw hTw
    (fun ε hε => (hlim.eventually (Iic_mem_nhds (by linarith : inner ℝ χ a < inner ℝ χ a + ε))))
  have h2 := hT.op_ae a
  rw [h] at h2
  exact h2.symm

end SOB1.GL
