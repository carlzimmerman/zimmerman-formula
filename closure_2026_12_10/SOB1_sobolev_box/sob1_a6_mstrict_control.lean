import SOB1

open MeasureTheory Real Set Filter Topology Metric

namespace SOB1.R3U

open SOB1.R3 (E3 vB vB_pos)

theorem unique_R3_twin {A : D3 → E3} (hAc : Continuous A)
    (hmono : ∀ p q : D3, 0 ≤ (p - q) (A p - A q))
    (hstrict : ∀ p q : D3, (p - q) (A p - A q) = 0 → p = q)
    {ρ u1 u2 : E3 → ℝ} (h1 : WeakSol A ρ u1) (h2 : WeakSol A ρ u2)
    (hlim : Tendsto (fun x => u1 x - u2 x) (cocompact E3) (𝓝 0))
    {K R0 ε : ℝ} (hε : 0 < ε)
    (hdec : ∀ x : E3, R0 ≤ ‖x‖ →
      |u1 x - u2 x| * ‖A (fderiv ℝ u1 x) - A (fderiv ℝ u2 x)‖ ≤ K * ‖x‖ ^ (-(2 + ε))) :
    u1 = u2 := by
  set w : E3 → ℝ := fun x => u1 x - u2 x
  set D : E3 → E3 := fun x => A (fderiv ℝ u1 x) - A (fderiv ℝ u2 x)
  set F : E3 → ℝ := fun x => (fderiv ℝ u1 x - fderiv ℝ u2 x) (D x)
  have hd1 : Differentiable ℝ u1 := h1.1.differentiable (by norm_num)
  have hd2 : Differentiable ℝ u2 := h2.1.differentiable (by norm_num)
  have hw : ContDiff ℝ 1 w := h1.1.sub h2.1
  have hwd : Differentiable ℝ w := hd1.sub hd2
  have hfw : ∀ x, fderiv ℝ w x = fderiv ℝ u1 x - fderiv ℝ u2 x := fun x => fderiv_sub (hd1 x) (hd2 x)
  have hc1 : Continuous (fderiv ℝ u1) := h1.1.continuous_fderiv (by norm_num)
  have hc2 : Continuous (fderiv ℝ u2) := h2.1.continuous_fderiv (by norm_num)
  have hDc : Continuous D := (hAc.comp hc1).sub (hAc.comp hc2)
  have hFc : Continuous F := (hc1.sub hc2).clm_apply hDc
  have hF0 : ∀ x, 0 ≤ F x := fun x => hmono _ _
  have hFz : ∀ x, F x = 0 := by
    by_contra hne
    push_neg at hne
    obtain ⟨x0, hx0⟩ := hne
    have hpos : 0 < F x0 := lt_of_le_of_ne (hF0 x0) (Ne.symm hx0)
    set a := F x0 / 2
    have ha : 0 < a := by positivity
    obtain ⟨δ, hδ, hball⟩ := Metric.isOpen_iff.1 (isOpen_lt continuous_const hFc) x0
      (show a < F x0 by simp only [a]; linarith)
    set m := (volume : Measure E3).real (ball x0 δ)
    have hm : 0 < m := ENNReal.toReal_pos (measure_ball_pos _ _ hδ).ne' measure_ball_lt_top.ne
    obtain ⟨C, hC0, hcut⟩ := cutoff
    set Kp := max K 0
    have hlimR : Tendsto (fun R : ℝ => 8 * C * Kp * vB * R ^ (-ε)) atTop (𝓝 0) := by
      simpa using (tendsto_rpow_neg_atTop hε).const_mul (8 * C * Kp * vB)
    obtain ⟨R, hRsmall, hRbig⟩ := ((hlimR.eventually (gt_mem_nhds (mul_pos ha hm))).and
      (eventually_ge_atTop (max (max R0 1) (‖x0‖ + δ)))).exists
    have hR1 : 1 ≤ R := le_trans (le_trans (le_max_right _ _) (le_max_left _ _)) hRbig
    have hRR0 : R0 ≤ R := le_trans (le_trans (le_max_left _ _) (le_max_left _ _)) hRbig
    have hRx : ‖x0‖ + δ ≤ R := le_trans (le_max_right _ _) hRbig
    have hR : 0 < R := by linarith
    obtain ⟨η, hη, hη01, hη1, hη0, hηb, hηin, hηout⟩ := hcut R hR
    have hηd : Differentiable ℝ η := hη.differentiable (by norm_num)
    have hηc : Continuous (fderiv ℝ η) := hη.continuous_fderiv (by norm_num)
    have hηs : HasCompactSupport η := HasCompactSupport.intro (isCompact_closedBall 0 (2 * R))
      fun x hx => hη0 x (by rw [mem_closedBall_zero_iff] at hx; exact not_le.1 hx)
    have hηfs : HasCompactSupport (fderiv ℝ η) := hηs.fderiv (𝕜 := ℝ)
    set φ : E3 → ℝ := fun x => η x * w x
    have hφ : ContDiff ℝ 1 φ := hη.mul hw
    have hφs : HasCompactSupport φ := hηs.mul_right
    have hφc : Continuous (fderiv ℝ φ) := hφ.continuous_fderiv (by norm_num)
    have hφfs : HasCompactSupport (fderiv ℝ φ) := hφs.fderiv (𝕜 := ℝ)
    have i1 := integrable_clm hφc (hAc.comp hc1) hφfs
    have i2 := integrable_clm hφc (hAc.comp hc2) hφfs
    have e0 : ∫ x, fderiv ℝ φ x (D x) = 0 := by
      have e : (fun x => fderiv ℝ φ x (D x)) =
          fun x => fderiv ℝ φ x (A (fderiv ℝ u1 x)) - fderiv ℝ φ x (A (fderiv ℝ u2 x)) := by
        funext x; simp only [D, map_sub]
      have hs := integral_sub i1 i2
      simp only [Function.comp_apply] at hs
      rw [e, hs, h1.2 φ hφ hφs, h2.2 φ hφ hφs, sub_self]
    have hsplit : ∀ x, fderiv ℝ φ x (D x) = η x * F x + w x * fderiv ℝ η x (D x) := fun x => by
      rw [show φ = η * w from rfl, fderiv_mul (hηd x) (hwd x), hfw]
      simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, smul_eq_mul, F]
    have iA : Integrable fun x => η x * F x :=
      (hη.continuous.mul hFc).integrable_of_hasCompactSupport hηs.mul_right
    have iB : Integrable fun x => w x * fderiv ℝ η x (D x) :=
      (hw.continuous.mul (hηc.clm_apply hDc)).integrable_of_hasCompactSupport
        (HasCompactSupport.mul_left (f := w) (hηfs.mono fun x hx => by
          rw [Function.mem_support] at hx ⊢; intro h; exact hx (by rw [h]; rfl)))
    have hsum : ∫ x, η x * F x = -∫ x, w x * fderiv ℝ η x (D x) := by
      have := e0; simp_rw [hsplit] at this; rw [integral_add iA iB] at this; linarith
    -- lower bound
    have hlow : a * m ≤ ∫ x, η x * F x := by
      have hind : Integrable ((ball x0 δ).indicator fun _ : E3 => a) :=
        (integrable_indicator_iff measurableSet_ball).2 (integrableOn_const measure_ball_lt_top.ne)
      have hle : (ball x0 δ).indicator (fun _ : E3 => a) ≤ fun x => η x * F x := fun x => by
        by_cases hx : x ∈ ball x0 δ
        · rw [indicator_of_mem hx]
          dsimp only
          have hxn : ‖x‖ ≤ R := by
            have := norm_le_of_mem_closedBall (ball_subset_closedBall (show x ∈ ball x0 δ from hx))
            have h3 : ‖x‖ ≤ ‖x0‖ + ‖x - x0‖ := by
              calc ‖x‖ = ‖x0 + (x - x0)‖ := by rw [add_sub_cancel]
                _ ≤ ‖x0‖ + ‖x - x0‖ := norm_add_le _ _
            have h4 : ‖x - x0‖ < δ := by rw [← dist_eq_norm]; exact hx
            linarith
          rw [hη1 x hxn, one_mul]; exact le_of_lt (hball hx)
        · rw [indicator_of_notMem hx]; exact mul_nonneg (hη01 x).1 (hF0 x)
      have := integral_mono hind iA hle
      rwa [integral_indicator measurableSet_ball, setIntegral_const, smul_eq_mul, mul_comm] at this
    -- upper bound
    set B := C / R * (Kp * R ^ (-(2 + ε)))
    have hB0 : 0 ≤ B := by positivity
    have hup : ∫ x, |w x * fderiv ℝ η x (D x)| ≤ (volume : Measure E3).real (closedBall 0 (2 * R)) * B := by
      have hind : Integrable ((closedBall (0 : E3) (2 * R)).indicator fun _ : E3 => B) :=
        (integrable_indicator_iff measurableSet_closedBall).2 (integrableOn_const measure_closedBall_lt_top.ne)
      have hle : (fun x => |w x * fderiv ℝ η x (D x)|) ≤ (closedBall (0 : E3) (2 * R)).indicator fun _ => B :=
        fun x => by
        by_cases h0 : fderiv ℝ η x = 0
        · simp only [h0, ContinuousLinearMap.zero_apply, mul_zero, abs_zero]
          exact indicator_nonneg (fun _ _ => hB0) x
        have hxR : R ≤ ‖x‖ := by by_contra h; exact h0 (hηin x (not_le.1 h))
        have hx2 : ‖x‖ ≤ 2 * R := by by_contra h; exact h0 (hηout x (not_le.1 h))
        rw [indicator_of_mem (mem_closedBall_zero_iff.2 hx2)]
        dsimp only
        rw [abs_mul]
        have hL := (fderiv ℝ η x).le_opNorm (D x)
        rw [Real.norm_eq_abs] at hL
        have hpow : ‖x‖ ^ (-(2 + ε)) ≤ R ^ (-(2 + ε)) := rpow_le_rpow_of_nonpos hR hxR (by linarith)
        have hdx := hdec x (hRR0.trans hxR)
        have hK : K * ‖x‖ ^ (-(2 + ε)) ≤ Kp * R ^ (-(2 + ε)) :=
          (mul_le_mul_of_nonneg_right (le_max_left K 0) (rpow_nonneg (norm_nonneg _) _)).trans
            (mul_le_mul_of_nonneg_left hpow (le_max_right K 0))
        calc |w x| * |fderiv ℝ η x (D x)| ≤ |w x| * (‖fderiv ℝ η x‖ * ‖D x‖) :=
              mul_le_mul_of_nonneg_left hL (abs_nonneg _)
          _ = ‖fderiv ℝ η x‖ * (|w x| * ‖D x‖) := by ring
          _ ≤ C / R * (Kp * R ^ (-(2 + ε))) :=
              mul_le_mul (hηb x) (hdx.trans hK) (by positivity) (by positivity)
      have := integral_mono iB.abs hind hle
      rwa [integral_indicator measurableSet_closedBall, setIntegral_const, smul_eq_mul] at this
    have hvol : (volume : Measure E3).real (closedBall 0 (2 * R)) = (2 * R) ^ 3 * vB := by
      rw [measureReal_def, Measure.addHaar_closedBall volume 0 (by positivity), finrank_euclideanSpace_fin,
        ENNReal.toReal_mul, ENNReal.toReal_ofReal (by positivity)]
      rfl
    have hpw : R ^ (-(2 + ε)) = R ^ (-ε) / R ^ 2 := by
      rw [show -(2 + ε) = -ε + -2 by ring, rpow_add hR, rpow_neg hR.le 2, rpow_two]; ring
    have hfin : (2 * R) ^ 3 * vB * B = 8 * C * Kp * vB * R ^ (-ε) := by
      simp only [B]; rw [hpw]; field_simp; ring
    have habs : -∫ x, w x * fderiv ℝ η x (D x) ≤ ∫ x, |w x * fderiv ℝ η x (D x)| :=
      (neg_le_abs _).trans (abs_integral_le_integral_abs)
    rw [hvol, hfin] at hup
    linarith
  have hgrad : ∀ x, fderiv ℝ w x = 0 := fun x => by
    rw [hfw, hstrict _ _ (hFz x), sub_self]
  have hconst : ∀ x, w x = w 0 := fun x => is_const_of_fderiv_eq_zero hwd hgrad x 0
  have hw0 : w 0 = 0 := by
    have : Tendsto (fun _ : E3 => w 0) (cocompact E3) (𝓝 0) := by
      refine hlim.congr fun x => ?_; exact hconst x
    exact tendsto_nhds_unique tendsto_const_nhds this
  funext x
  have := hconst x
  rw [hw0] at this
  exact sub_eq_zero.1 this

end SOB1.R3U
