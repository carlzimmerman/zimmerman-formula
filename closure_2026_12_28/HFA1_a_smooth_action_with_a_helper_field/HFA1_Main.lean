import HFA1_Statement
/-! HFA1, proofs of the frozen statements H1 to H10, and that the altered statements A1 and A2 are false. -/
open Real Set Filter Topology

namespace HFA1

theorem h1 : H1 := by
  intro a0 s η
  have h : HasDerivAt (fun y => lagh a0 s y) (Real.exp (-η) * (-1) * s ^ 2 / 2 + a0 ^ 2 * (Real.cosh η - 1)) η := by
    unfold lagh pot
    exact (((((hasDerivAt_id' η).neg).exp).mul_const (s ^ 2)).div_const 2).add
      (((Real.hasDerivAt_sinh η).sub (hasDerivAt_id' η)).const_mul (a0 ^ 2))
  convert h using 1
  unfold slope; ring

/-- the slope in the helper, written with x = e^eta -/
lemma slope_eq (a0 s η : ℝ) : slope a0 s η =
    (a0 * (Real.exp η - 1) - s) * (a0 * (Real.exp η - 1) + s) / (2 * Real.exp η) := by
  have hx : Real.exp η ≠ 0 := (Real.exp_pos η).ne'
  unfold slope
  rw [Real.cosh_eq, Real.exp_neg]
  field_simp
  ring

theorem h2 : H2 := by
  intro a0 s η ha hs
  have hx : 0 < Real.exp η := Real.exp_pos η
  have ha' : a0 ≠ 0 := ha.ne'
  rw [slope_eq, div_eq_zero_iff, mul_eq_zero]
  constructor
  · rintro ((h | h) | h)
    · left; field_simp; linarith
    · right; field_simp; linarith
    · exact absurd h (by positivity)
  · rintro (h | h)
    · left; left; rw [h]; field_simp; ring
    · left; right; rw [h]; field_simp; ring

theorem h3 : H3 := by
  intro a0 s ha hs
  have ha' : a0 ≠ 0 := ha.ne'
  have hp : 0 < 1 + s / a0 := by positivity
  have has : a0 + s ≠ 0 := by positivity
  refine ⟨?_, ?_⟩
  · rw [Real.exp_neg, Real.exp_log hp]; unfold Qlaw; field_simp
  · have hint : ∫ z in (0 : ℝ)..s, Qlaw a0 z =
        (a0 * s - a0 ^ 2 * Real.log (1 + s / a0)) - (a0 * 0 - a0 ^ 2 * Real.log (1 + 0 / a0)) := by
      refine intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun z => a0 * z - a0 ^ 2 * Real.log (1 + z / a0))
        (f' := fun z => Qlaw a0 z) ?_ ?_
      · intro z hz
        rw [Set.uIcc_of_le hs] at hz
        have hz0 : 0 ≤ z := hz.1
        have hz1 : 0 < 1 + z / a0 := by positivity
        have hz2 : a0 + z ≠ 0 := by positivity
        have hd : HasDerivAt (fun z => a0 * z - a0 ^ 2 * Real.log (1 + z / a0)) (a0 * 1 - a0 ^ 2 * (1 / a0 / (1 + z / a0))) z :=
          ((hasDerivAt_id' z).const_mul a0).sub
            (((((hasDerivAt_id' z).div_const a0).const_add 1).log hz1.ne').const_mul (a0 ^ 2))
        have hv : a0 * 1 - a0 ^ 2 * (1 / a0 / (1 + z / a0)) = Qlaw a0 z := by
          unfold Qlaw; field_simp; ring
        exact hd.congr_deriv hv
      · apply ContinuousOn.intervalIntegrable
        rw [Set.uIcc_of_le hs]
        show ContinuousOn (fun z => a0 * z / (a0 + z)) (Icc 0 s)
        refine ContinuousOn.div (continuousOn_const.mul continuousOn_id) (continuousOn_const.add continuousOn_id) ?_
        intro z hz
        have hz0 : 0 ≤ z := hz.1
        positivity
    rw [hint]
    unfold lagh pot
    rw [Real.sinh_eq, Real.exp_neg, Real.exp_log hp]
    simp only [zero_div, add_zero, Real.log_one, mul_zero, sub_zero]
    field_simp
    ring

theorem h4 : H4 := by
  intro a0 ha
  refine ⟨?_, ?_⟩
  · have h1 : Tendsto (fun s : ℝ => 1 / (a0 + s)) (𝓝[>] 0) (𝓝 (1 / (a0 + 0))) := by
      have hc : ContinuousAt (fun s : ℝ => 1 / (a0 + s)) 0 :=
        ContinuousAt.div continuousAt_const (continuousAt_const.add continuousAt_id) (by simpa using ha.ne')
      exact hc.tendsto.mono_left nhdsWithin_le_nhds
    rw [add_zero] at h1
    unfold Equal
    refine Tendsto.congr' ?_ h1
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : (0 : ℝ) < s := hs
    have has : a0 + s ≠ 0 := by positivity
    unfold Qlaw; field_simp; ring
  · intro g hg
    have hag : a0 + g ≠ 0 := by positivity
    unfold Qlaw; field_simp; ring

theorem h5 : H5 := by
  intro a0 s ha hs hsa
  have ha' : a0 ≠ 0 := ha.ne'
  have hd : 0 < a0 - s := by linarith
  have hp : 0 < 1 - s / a0 := by rw [sub_pos, div_lt_one ha]; exact hsa
  refine ⟨?_, ?_, ?_⟩
  · rw [Real.exp_neg, Real.exp_log hp]; unfold Qmir; field_simp
  · unfold Qmir; rw [lt_div_iff₀ hd]; nlinarith [mul_pos hs hs]
  · unfold Qmir; field_simp; ring

/-- the slope of the energy in the helper, written with x = e^eta -/
lemma eslope_eq (a0 D η : ℝ) : eslope a0 D η =
    (a0 - Real.exp η * (a0 - D)) * (Real.exp η * (a0 + D) - a0) / (2 * Real.exp η) := by
  have hx : Real.exp η ≠ 0 := (Real.exp_pos η).ne'
  unfold eslope
  rw [Real.cosh_eq, Real.exp_neg]
  field_simp
  ring

theorem h6 : H6 := by
  intro a0 D ha hD hDa
  have hm : 0 < a0 - D := by linarith
  have hp : 0 < a0 + D := by linarith
  have h1 : 0 < a0 / (a0 - D) := div_pos ha hm
  have h2 : 0 < a0 / (a0 + D) := div_pos ha hp
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro η
    have h : HasDerivAt (fun y => enh a0 D y) (Real.exp η * D ^ 2 / 2 - a0 ^ 2 * (Real.cosh η - 1)) η := by
      unfold enh pot
      exact (((Real.hasDerivAt_exp η).mul_const (D ^ 2)).div_const 2).sub
        (((Real.hasDerivAt_sinh η).sub (hasDerivAt_id' η)).const_mul (a0 ^ 2))
    exact h
  · rw [eslope_eq, Real.exp_log h1]
    have : a0 - a0 / (a0 - D) * (a0 - D) = 0 := by field_simp; ring
    rw [this]; simp
  · rw [eslope_eq, Real.exp_log h2]
    have : a0 / (a0 + D) * (a0 + D) - a0 = 0 := by field_simp; ring
    rw [this]; simp
  · intro η hlo hhi
    have hx : 0 < Real.exp η := Real.exp_pos η
    have e1 : a0 / (a0 + D) < Real.exp η := (Real.log_lt_iff_lt_exp h2).mp hlo
    have e2 : Real.exp η < a0 / (a0 - D) := (Real.lt_log_iff_exp_lt h1).mp hhi
    have f1 : a0 < Real.exp η * (a0 + D) := (div_lt_iff₀ hp).mp e1
    have f2 : Real.exp η * (a0 - D) < a0 := (lt_div_iff₀ hm).mp e2
    rw [eslope_eq]
    exact div_pos (mul_pos (by linarith) (by linarith)) (by positivity)
  · intro η hlo
    have hx : 0 < Real.exp η := Real.exp_pos η
    have e1 : a0 / (a0 - D) < Real.exp η := (Real.log_lt_iff_lt_exp h1).mp hlo
    have f1 : a0 < Real.exp η * (a0 - D) := (div_lt_iff₀ hm).mp e1
    have f2 : 0 < Real.exp η * D := mul_pos hx hD
    rw [eslope_eq]
    exact div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos (by linarith) (by nlinarith)) (by positivity)
  · intro η hhi
    have hx : 0 < Real.exp η := Real.exp_pos η
    have e1 : Real.exp η < a0 / (a0 + D) := (Real.lt_log_iff_exp_lt h2).mp hhi
    have f1 : Real.exp η * (a0 + D) < a0 := (lt_div_iff₀ hp).mp e1
    have f2 : 0 < Real.exp η * D := mul_pos hx hD
    rw [eslope_eq]
    exact div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg (by nlinarith) (by linarith)) (by positivity)

theorem h7 : H7 := by
  intro a0
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro η; unfold pot; rw [Real.sinh_neg]; ring
  · intro η
    unfold pot
    exact ((Real.hasDerivAt_sinh η).sub (hasDerivAt_id' η)).const_mul (a0 ^ 2)
  · intro η
    exact ((Real.hasDerivAt_cosh η).sub_const 1).const_mul (a0 ^ 2)
  · intro η
    exact (Real.hasDerivAt_sinh η).const_mul (a0 ^ 2)
  · simp
  · simp
  · simp

theorem h8 : H8 := by
  intro a0 s ha hs
  have ha' : a0 ≠ 0 := ha.ne'
  have hs' : s ≠ 0 := hs.ne'
  have has : a0 + s ≠ 0 := by positivity
  refine ⟨?_, ?_, ?_⟩
  · have hd : HasDerivAt (fun z => a0 * z / (a0 + z)) ((a0 * 1 * (a0 + s) - a0 * s * 1) / (a0 + s) ^ 2) s :=
      ((hasDerivAt_id' s).const_mul a0).div ((hasDerivAt_id' s).const_add a0) has
    unfold Qlaw
    convert hd using 1
    rw [div_left_inj' (pow_ne_zero 2 has)]; ring
  · unfold Qlaw; field_simp
  · intro hsa
    have hm : a0 - s ≠ 0 := by have : 0 < a0 - s := by linarith
                               exact this.ne'
    refine ⟨?_, ?_⟩
    · have hd : HasDerivAt (fun z => a0 * z / (a0 - z)) ((a0 * 1 * (a0 - s) - a0 * s * (-1)) / (a0 - s) ^ 2) s :=
        ((hasDerivAt_id' s).const_mul a0).div ((hasDerivAt_id' s).const_sub a0) hm
      unfold Qmir
      convert hd using 1
      rw [div_left_inj' (pow_ne_zero 2 hm)]; ring
    · unfold Qmir; field_simp

theorem h9 : H9 := by
  intro a0 ha
  refine ⟨?_, ?_⟩
  · intro s hs
    have has : 0 < a0 + s := by positivity
    unfold Qlaw; rw [div_lt_iff₀ has]; nlinarith [mul_pos ha ha]
  · intro D hD hDa
    have hm : 0 < a0 - D := by linarith
    refine ⟨a0 * D / (a0 - D), div_nonneg (mul_nonneg ha.le hD) hm.le, ?_⟩
    have hm' : a0 - D ≠ 0 := hm.ne'
    have ha' : a0 ≠ 0 := ha.ne'
    have h0 : a0 + a0 * D / (a0 - D) = a0 ^ 2 / (a0 - D) := by field_simp; ring
    unfold Qlaw
    rw [h0]; field_simp

theorem h10 : H10 := by
  intro a0 a1 k ha hk h
  unfold Equal at h
  have hs : Tendsto (fun s : ℝ => s) (𝓝[>] 0) (𝓝 0) := tendsto_id.mono_left nhdsWithin_le_nhds
  have hp := hs.mul h
  have hq : Tendsto (fun s : ℝ => 1 - k * a0 / (a0 + s)) (𝓝[>] 0) (𝓝 (1 - k * a0 / (a0 + 0))) := by
    have hc : ContinuousAt (fun s : ℝ => 1 - k * a0 / (a0 + s)) 0 :=
      continuousAt_const.sub (ContinuousAt.div continuousAt_const (continuousAt_const.add continuousAt_id) (by simpa using ha.ne'))
    exact hc.tendsto.mono_left nhdsWithin_le_nhds
  have he : (fun s : ℝ => s * ((s - k * Qlaw a0 s) / s ^ 2)) =ᶠ[𝓝[>] 0] fun s => 1 - k * a0 / (a0 + s) := by
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : (0 : ℝ) < s := hs
    have has : a0 + s ≠ 0 := by positivity
    unfold Qlaw; field_simp
  have hu := tendsto_nhds_unique (hp.congr' he) hq
  have h2 : k * a0 / (a0 + 0) = k := by rw [add_zero]; field_simp
  rw [h2, zero_mul] at hu
  exact hk (by linarith)

theorem a1_false : ¬ A1 := by
  intro h
  have := h 2 1 (by norm_num) (by norm_num) (by norm_num)
  unfold Qmir at this
  norm_num at this

theorem a2_false : ¬ A2 := by
  intro h
  have hlt : Real.log ((1 : ℝ) / (1 - 1 / 2)) < Real.log ((1 : ℝ) / (1 - 1 / 2)) + 1 := by linarith
  have h1 := h 1 (1 / 2) (by norm_num) (by norm_num) (by norm_num) _ hlt
  have h2 := (h6 1 (1 / 2) (by norm_num) (by norm_num) (by norm_num)).2.2.2.2.1 _ hlt
  linarith

/-- everything at once -/
theorem all : H1 ∧ H2 ∧ H3 ∧ H4 ∧ H5 ∧ H6 ∧ H7 ∧ H8 ∧ H9 ∧ H10 ∧ ¬ A1 ∧ ¬ A2 :=
  ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, a1_false, a2_false⟩

end HFA1

#print axioms HFA1.all
