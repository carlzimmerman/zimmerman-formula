import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.EX

open SOB1.R3 (E3)

theorem minty_trick_twin {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] {T : H → H}
    (hmono : ∀ u v, 0 ≤ inner ℝ (T u - T v) (u - v)) {a χ : H}
    (hline : ∀ w : H, ContinuousAt (fun t : ℝ => T (a - t • w)) 0) {an : ℕ → H}
    (hw : ∀ z, Tendsto (fun n => inner ℝ (an n) z) atTop (𝓝 (inner ℝ a z)))
    (hTw : ∀ z, Tendsto (fun n => inner ℝ (T (an n)) z) atTop (𝓝 (inner ℝ χ z)))
    (hlim : ∀ ε > 0, ∀ᶠ n in atTop, inner ℝ (T (an n)) (an n) ≤ inner ℝ χ a + ε) : T a = χ := by
  -- step A: <chi - T v, a - v> >= 0 for every v
  have hA : ∀ v, 0 ≤ inner ℝ (χ - T v) (a - v) := by
    intro v
    have key : ∀ ε > 0, 0 ≤ inner ℝ χ a + ε - inner ℝ χ v - inner ℝ (T v) a + inner ℝ (T v) v := by
      intro ε hε
      have ht : Tendsto (fun n => inner ℝ χ a + ε - inner ℝ (T (an n)) v - inner ℝ (an n) (T v) + inner ℝ (T v) v)
          atTop (𝓝 (inner ℝ χ a + ε - inner ℝ χ v - inner ℝ a (T v) + inner ℝ (T v) v)) :=
        (((tendsto_const_nhds.sub (hTw v)).sub (hw (T v))).add tendsto_const_nhds)
      rw [real_inner_comm (T v) a] at ht
      refine ge_of_tendsto ht ?_
      filter_upwards [hlim ε hε] with n hn
      have hm := hmono (an n) v
      simp only [inner_sub_left, inner_sub_right] at hm
      rw [real_inner_comm (T v) (an n)]
      linarith
    have : 0 ≤ inner ℝ χ a - inner ℝ χ v - inner ℝ (T v) a + inner ℝ (T v) v := by
      refine le_of_forall_pos_le_add fun ε hε => ?_
      have := key ε hε; linarith
    simp only [inner_sub_left, inner_sub_right]; linarith
  -- step B: <chi - T a, w> >= 0 for every w
  have hB : ∀ w, 0 ≤ inner ℝ (χ - T a) w := by
    intro w
    have hcont : Tendsto (fun t : ℝ => inner ℝ (χ - T (a - t • w)) w) (𝓝[>] 0) (𝓝 (inner ℝ (χ - T a) w)) := by
      have h1 := (hline w).tendsto
      simp only [zero_smul, sub_zero] at h1
      exact ((tendsto_const_nhds.sub h1).inner tendsto_const_nhds).mono_left nhdsWithin_le_nhds
    refine ge_of_tendsto hcont ?_
    filter_upwards [self_mem_nhdsWithin] with t (ht : 0 < t)
    have h := hA (a - t • w)
    rw [show a - (a - t • w) = t • w by abel, real_inner_smul_right] at h
    exact nonneg_of_mul_nonneg_right (by linarith) ht
  have h := hB (-(χ - T a))
  rw [inner_neg_right, real_inner_self_eq_norm_sq] at h
  have : ‖χ - T a‖ = 0 := by nlinarith [norm_nonneg (χ - T a)]
  exact (sub_eq_zero.1 (norm_eq_zero.1 this)).symm

end SOB1.EX
