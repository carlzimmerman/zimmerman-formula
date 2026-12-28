import LCC20_Vary
/-! WHAT THE SLOPE OF A CUT-OFF GIVES WITH SOMETHING THAT JUMPS: the jump, summed over the slice. So a sum over space-time of two parts that is zero whenever both are cut off around a moment, the second with the cut-off's slope, is minus that jump when nothing is cut off. Calculus only. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC20
open LCC1 LCC2 LCC3 LCC19.Cut

/-- a sum over space-time is a sum over time of sums over the slices -/
lemma layers {f : Event → ℝ} (hf : Integrable f) : ∫ e, f e = ∫ t : ℝ, ∫ x : Fin 3 → ℝ, f (Fin.cons t x) := by
  have m := (volume_preserving_piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm
  have ec : ∀ (t : ℝ) (x : Fin 3 → ℝ), (MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm (t, x) = (Fin.cons t x : Event) := fun t x => by
    rw [MeasurableEquiv.piFinSuccAbove_symm_apply, Fin.insertNthEquiv_zero]; rfl
  have a := m.integral_comp (MeasurableEquiv.measurableEmbedding _) f
  have i : Integrable (fun p : ℝ × (Fin 3 → ℝ) => f ((MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm p)) (volume.prod volume) := (m.integrable_comp_emb (MeasurableEquiv.measurableEmbedding _)).2 hf
  have b := integral_prod _ i
  simp only [ec] at b
  rw [← a, ← b]
  exact integral_congr_ae (ae_of_all _ fun p => congrArg f (ec p.1 p.2))

/-- the slope of the cut-off, told by its own time -/
noncomputable def cs (z : ℝ) (n : ℕ) (t : ℝ) : ℝ := ((n : ℝ) + 1) * deriv cof (((n : ℝ) + 1) * (t - z))
lemma cof_int_right : ∫ s in Ioi (0 : ℝ), deriv cof s = 1 := by
  have a := integral_Ioi_of_hasDerivAt_of_tendsto (f := cof) (f' := deriv cof) (a := 0) (m := 1) (cof_cd.continuous.continuousWithinAt)
    (fun s _ => (cof_cd.differentiable (by simp) s).hasDerivAt) (((Continuous.integrable_of_hasCompactSupport cof_d_cont (HasCompactSupport.intro (isCompact_Icc (a := (-2 : ℝ)) (b := 2)) fun s hs => cof_d_far (by
      by_contra h; exact hs (abs_le.1 (not_lt.1 h))))).integrableOn))
    (tendsto_const_nhds.congr' (by filter_upwards [eventually_ge_atTop (2 : ℝ)] with s hs using (cof_far (hs.trans (le_abs_self s))).symm))
  rw [a, cof_near (by simp), sub_zero]
lemma cof_int_left : ∫ s in Iio (0 : ℝ), deriv cof s = -1 := by
  have a := integral_Iic_of_hasDerivAt_of_tendsto (f := cof) (f' := deriv cof) (a := 0) (m := 1) (cof_cd.continuous.continuousWithinAt)
    (fun s _ => (cof_cd.differentiable (by simp) s).hasDerivAt) (((Continuous.integrable_of_hasCompactSupport cof_d_cont (HasCompactSupport.intro (isCompact_Icc (a := (-2 : ℝ)) (b := 2)) fun s hs => cof_d_far (by
      by_contra h; exact hs (abs_le.1 (not_lt.1 h))))).integrableOn))
    (tendsto_const_nhds.congr' (by filter_upwards [eventually_le_atBot (-2 : ℝ)] with s hs using (cof_far (by rw [abs_of_nonpos (by linarith)]; linarith)).symm))
  rw [← integral_Iic_eq_integral_Iio, a, cof_near (by simp), zero_sub]

/-- the slope of a cut-off around z picks what comes after z less what comes before -/
theorem pick {γ : ℝ → ℝ} {z δ G gm gp : ℝ} (hδ : 0 < δ) (mγ : AEStronglyMeasurable γ) (bd : ∀ t, |t - z| < δ → t ≠ z → |γ t| ≤ G) (lm : Tendsto γ (𝓝[<] z) (𝓝 gm)) (lp : Tendsto γ (𝓝[>] z) (𝓝 gp)) :
    Tendsto (fun n : ℕ => ∫ t, cs z n t * γ t) atTop (𝓝 (gp - gm)) := by
  obtain ⟨M, M0, hM⟩ := cof_d_bdd
  -- in the cut-off's own time
  have sub : ∀ n : ℕ, ∫ t, cs z n t * γ t = ∫ s, deriv cof s * γ (z + s / ((n : ℝ) + 1)) := fun n => by
    have q : (0 : ℝ) < (n : ℝ) + 1 := by positivity
    have a := Measure.integral_comp_div (fun s : ℝ => cs z n (z + s) * γ (z + s)) ((n : ℝ) + 1)
    have b : ∫ s, cs z n (z + s) * γ (z + s) = ∫ t, cs z n t * γ t := integral_add_left_eq_self (fun t => cs z n t * γ t) z
    rw [b, abs_of_pos q, smul_eq_mul] at a
    have c : ∀ s : ℝ, cs z n (z + s / ((n : ℝ) + 1)) * γ (z + s / ((n : ℝ) + 1)) = ((n : ℝ) + 1) * (deriv cof s * γ (z + s / ((n : ℝ) + 1))) := fun s => by
      unfold cs; rw [show ((n : ℝ) + 1) * (z + s / ((n : ℝ) + 1) - z) = s by field_simp; ring]; ring
    simp only [c] at a
    rw [integral_const_mul] at a
    exact (mul_left_cancel₀ q.ne' a).symm
  simp only [sub]
  -- the limit, event by event
  let L : ℝ → ℝ := fun s => deriv cof s * if s < 0 then gm else gp
  have lim : Tendsto (fun n : ℕ => ∫ s, deriv cof s * γ (z + s / ((n : ℝ) + 1))) atTop (𝓝 (∫ s, L s)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun s => if |s| ≤ 2 then M * G else 0) ?_ ?_ ?_ ?_
    · filter_upwards with n
      have q : (0 : ℝ) < (n : ℝ) + 1 := by positivity
      refine cof_d_cont.aestronglyMeasurable.mul ?_
      have e : Measure.QuasiMeasurePreserving (fun s : ℝ => z + s / ((n : ℝ) + 1)) := by
        have h1 : Measure.QuasiMeasurePreserving (fun s : ℝ => z + s) := (measurePreserving_add_left volume z).quasiMeasurePreserving
        have h2 : Measure.QuasiMeasurePreserving (fun s : ℝ => ((n : ℝ) + 1)⁻¹ * s) := by
          refine ⟨measurable_const_mul _, ?_⟩
          rw [Real.map_volume_mul_left (inv_ne_zero q.ne')]
          exact Measure.smul_absolutelyContinuous
        have h3 := h1.comp h2
        have h4 : ((fun s : ℝ => z + s) ∘ fun s : ℝ => ((n : ℝ) + 1)⁻¹ * s) = fun s : ℝ => z + s / ((n : ℝ) + 1) := funext fun s => by simp only [Function.comp_apply]; rw [div_eq_inv_mul]
        rwa [h4] at h3
      exact mγ.comp_quasiMeasurePreserving e
    · obtain ⟨n0, hn0⟩ := exists_nat_gt (2 / δ)
      filter_upwards [eventually_ge_atTop n0] with n hn
      have q : (0 : ℝ) < (n : ℝ) + 1 := by positivity
      have qd : 2 < δ * ((n : ℝ) + 1) := by
        rw [div_lt_iff₀ hδ] at hn0; have : (n0 : ℝ) ≤ n := by exact_mod_cast hn
        nlinarith
      filter_upwards [Measure.ae_ne volume (0 : ℝ)] with s hs
      by_cases h : |s| ≤ 2
      · rw [ite_eq_left h, Real.norm_eq_abs, abs_mul]
        refine mul_le_mul (hM s) (bd _ ?_ ?_) (abs_nonneg _) M0
        · rw [add_sub_cancel_left, abs_div, abs_of_pos q, div_lt_iff₀ q]; linarith
        · intro h'; have : s / ((n : ℝ) + 1) = 0 := by linarith
          exact hs ((div_eq_zero_iff.1 this).resolve_right q.ne')
      · rw [ite_eq_right h, cof_d_far (not_le.1 h), zero_mul, norm_zero]
    · have : (fun s : ℝ => if |s| ≤ 2 then M * G else 0) = (Icc (-2 : ℝ) 2).indicator fun _ => M * G := by
        funext s; simp only [indicator, mem_Icc, abs_le]
      rw [this]; exact (integrable_indicator_iff measurableSet_Icc).2 (integrableOn_const (by simp))
    · filter_upwards [Measure.ae_ne volume (0 : ℝ)] with s hs
      refine tendsto_const_nhds.mul ?_
      have to0 : Tendsto (fun n : ℕ => z + s / ((n : ℝ) + 1)) atTop (𝓝 z) := by
        have a : Tendsto (fun n : ℕ => s / ((n : ℝ) + 1)) atTop (𝓝 0) := tendsto_const_nhds.div_atTop (tendsto_atTop_add_const_right _ _ tendsto_natCast_atTop_atTop)
        simpa using a.const_add z
      rcases lt_or_gt_of_ne hs with h | h
      · rw [ite_eq_left h]
        refine lm.comp (tendsto_nhdsWithin_iff.2 ⟨to0, Eventually.of_forall fun n => ?_⟩)
        have : s / ((n : ℝ) + 1) < 0 := div_neg_of_neg_of_pos h (by positivity)
        show z + s / ((n : ℝ) + 1) < z; linarith
      · rw [ite_eq_right h.not_gt]
        refine lp.comp (tendsto_nhdsWithin_iff.2 ⟨to0, Eventually.of_forall fun n => ?_⟩)
        have : 0 < s / ((n : ℝ) + 1) := div_pos h (by positivity)
        show z < z + s / ((n : ℝ) + 1); linarith
  have dI : Integrable (deriv cof) := Continuous.integrable_of_hasCompactSupport cof_d_cont (HasCompactSupport.intro (isCompact_Icc (a := (-2 : ℝ)) (b := 2)) fun s hs => cof_d_far (by
      by_contra h; exact hs (abs_le.1 (not_lt.1 h))))
  have val : ∫ s, L s = gp - gm := by
    have L1 : ∀ s ∈ Iio (0 : ℝ), L s = deriv cof s * gm := fun s hs => by have h : s < 0 := hs; show deriv cof s * (if s < 0 then gm else gp) = _; rw [ite_eq_left h]
    have L2 : ∀ s ∈ (Iio (0 : ℝ))ᶜ, L s = deriv cof s * gp := fun s hs => by have h : ¬ s < 0 := hs; show deriv cof s * (if s < 0 then gm else gp) = _; rw [ite_eq_right h]
    have IL : Integrable L := by
      rw [← integrableOn_univ, ← union_compl_self (Iio (0 : ℝ))]
      have i1 : IntegrableOn (fun s => deriv cof s * gm) (Iio 0) := (dI.mul_const gm).integrableOn
      have i2 : IntegrableOn (fun s => deriv cof s * gp) (Iio 0)ᶜ := (dI.mul_const gp).integrableOn
      exact (i1.congr_fun (fun s hs => (L1 s hs).symm) measurableSet_Iio).union (i2.congr_fun (fun s hs => (L2 s hs).symm) measurableSet_Iio.compl)
    rw [← integral_add_compl measurableSet_Iio IL, setIntegral_congr_fun measurableSet_Iio L1, setIntegral_congr_fun measurableSet_Iio.compl L2, integral_mul_const, integral_mul_const, cof_int_left,
      show (Iio (0 : ℝ))ᶜ = Ici 0 from by ext s; simp, integral_Ici_eq_integral_Ioi, cof_int_right]
    ring
  rw [val] at lim; exact lim
end LCC20
