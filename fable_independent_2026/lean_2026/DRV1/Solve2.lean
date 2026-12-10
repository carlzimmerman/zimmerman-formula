import DRV1.Split
import Mathlib.Analysis.SpecialFunctions.JapaneseBracket

/-!
# DRV1 addendum A5: finishing QUMOND's second solve

Lane DRV1, addendum A5 (criteria FROZEN_CRITERIA_A5.md, origin 3960557cbb).
* Z1 `null_no_go`: at the isotropic null g_N = -c x no potential C^2 at the null has gradient -V(g_N) elsewhere
  (the QUMOND field grows like sqrt(a0 c |x|)): a classical second solve does not exist; it is read weakly.
* Z2 `newtonPot_zero_monopole`: a continuous compactly supported source with zero total mass has |x| u(x) -> 0.
* Z3 `phiW_pointwise`, `phiW_integrable`: for W continuous with |W(y)| <= C/(1 + |y|)^3 the potential
  Phi_W(x) = (1/4 pi) integral W(y).(x - y)/|x - y|^3 dy (`PhiW`) converges absolutely at every x.
* Z4 `grad_kernel_identity` (integral <t, v>/|t|^3 lap psi (y - t) dt = 4 pi D_v psi (y), by a regularized kernel
  and dominated convergence), `phiW_weak` (Fubini): integral Phi_W lap psi = -integral W . grad psi for every psi
  C^3 with compact support, i.e. lap Phi_W = div W in the weak sense.
* Z5 `gN_ne_zero_far`: the nulls of g_N lie in a bounded ball.
RESIDUAL: Z3/Z4 hold for every continuous W = O(|y|^-3); A4's W = V(g_N) - V(g_pm) is singular at x = 0 (the
point-mass monopole), so the QUMOND assembly needs a smooth monopole V(g_s) = -grad Phi_s and the continuity of g_N;
AQUAL existence; densities without compact support.
-/

open MeasureTheory Filter Topology Metric

namespace DRV1

/-! ## Z1: no classical (C^2) second solve at an isotropic null -/

/-- Z1 NO-GO: near the isotropic linear null g_N = -c x (the centre of a smooth spherical density) no potential
that is C^2 at the null has gradient minus the QUMOND field V(g_N) at every other point. -/
theorem null_no_go {a0 c : ℝ} (ha : 0 < a0) (hc : 0 < c) (Phi : E3 → ℝ)
    (hgrad : ∀ x : E3, x ≠ 0 → ∀ v : E3, fderiv ℝ Phi x v = -inner ℝ (phantomV a0 (-(c • x))) v) :
    ¬ ContDiffAt ℝ 2 Phi 0 := by
  intro hC
  set e : E3 := ax 0
  have he : ‖e‖ = 1 := ax_norm 0
  have hee : inner ℝ e e = (1 : ℝ) := by rw [real_inner_self_eq_norm_sq, he]; norm_num
  have hD : DifferentiableAt ℝ (fderiv ℝ Phi) 0 :=
    (hC.fderiv_right (m := 1) (by norm_num)).differentiableAt (by norm_num)
  set h : ℝ → ℝ := fun t => fderiv ℝ Phi (t • e) e
  have hline : DifferentiableAt ℝ (fun t : ℝ => fderiv ℝ Phi (t • e)) 0 := by
    have h0 : DifferentiableAt ℝ (fderiv ℝ Phi) ((0 : ℝ) • e) := by rw [zero_smul]; exact hD
    exact h0.comp (0 : ℝ) (differentiableAt_id.smul_const e)
  have hh : DifferentiableAt ℝ h 0 := hline.clm_apply (differentiableAt_const e)
  -- the values of h for t > 0
  set f : ℝ → ℝ := fun t => nuB (c * t / a0) * (c * t)
  have hf : ∀ t : ℝ, 0 < t → h t = f t := by
    intro t ht
    have hne : t • e ≠ 0 := smul_ne_zero ht.ne' (by rw [← norm_ne_zero_iff, he]; norm_num)
    have hg : -(c • (t • e)) ≠ 0 := neg_ne_zero.mpr (smul_ne_zero hc.ne' hne)
    have hn : ‖-(c • (t • e))‖ = c * t := by
      rw [norm_neg, norm_smul, norm_smul, he, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos hc,
        abs_of_pos ht, mul_one]
    simp only [h, f]
    rw [hgrad _ hne, phantomV, if_neg hg, hn]
    simp only [inner_smul_left, inner_neg_left, RCLike.conj_to_real, hee]
    ring
  have hfsq : ∀ t : ℝ, 0 < t → a0 * c * t ≤ f t ^ 2 := by
    intro t ht
    have hy : 0 < c * t / a0 := by positivity
    have hnu : 1 / (c * t / a0) ≤ nuB (c * t / a0) ^ 2 := by
      unfold nuB
      have hs := Real.sq_sqrt (show (0 : ℝ) ≤ 1 / 4 + 1 / (c * t / a0) by positivity)
      nlinarith [Real.sqrt_nonneg (1 / 4 + 1 / (c * t / a0))]
    have : f t ^ 2 = nuB (c * t / a0) ^ 2 * (c * t) ^ 2 := by simp only [f]; ring
    rw [this]
    have e1 : a0 * c * t = 1 / (c * t / a0) * (c * t) ^ 2 := by field_simp
    rw [e1]; exact mul_le_mul_of_nonneg_right hnu (by positivity)
  have hfup : ∀ t : ℝ, 0 < t → f t ≤ c * t + Real.sqrt (a0 * (c * t)) := by
    intro t ht
    have := phantomV_bound ha (-(c • (t • e)))
    have hn : ‖-(c • (t • e))‖ = c * t := by
      rw [norm_neg, norm_smul, norm_smul, he, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos hc,
        abs_of_pos ht, mul_one]
    rw [hn] at this
    have hnu : 0 ≤ nuB (c * t / a0) := by unfold nuB; positivity
    have : f t = ‖phantomV a0 (-(c • (t • e)))‖ := by
      have hne : t • e ≠ 0 := smul_ne_zero ht.ne' (by rw [← norm_ne_zero_iff, he]; norm_num)
      have hg : -(c • (t • e)) ≠ 0 := neg_ne_zero.mpr (smul_ne_zero hc.ne' hne)
      rw [phantomV, if_neg hg, norm_smul, hn, Real.norm_eq_abs, abs_of_nonneg hnu]
    linarith
  -- h(0) = 0
  have hlim0 : Tendsto h (𝓝[>] 0) (𝓝 0) := by
    have hup : Tendsto (fun t : ℝ => c * t + Real.sqrt (a0 * (c * t))) (𝓝[>] 0) (𝓝 0) := by
      have : Continuous (fun t : ℝ => c * t + Real.sqrt (a0 * (c * t))) := by fun_prop
      have := (this.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Set.Ioi (0 : ℝ)))
      simpa using this
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hup ?_ ?_
    · filter_upwards [self_mem_nhdsWithin] with t ht
      rw [hf t ht]; simp only [f]; have : 0 ≤ nuB (c * t / a0) := by unfold nuB; positivity
      have : 0 < c * t := mul_pos hc ht
      positivity
    · filter_upwards [self_mem_nhdsWithin] with t ht
      rw [hf t ht]; exact hfup t ht
  have h00 : h 0 = 0 :=
    tendsto_nhds_unique ((hh.continuousAt.tendsto).mono_left nhdsWithin_le_nhds) hlim0
  -- linear bound from differentiability at 0
  set d := deriv h 0
  have hlo := hh.hasDerivAt
  rw [hasDerivAt_iff_isLittleO] at hlo
  have hev := hlo.def (show (0 : ℝ) < 1 by norm_num)
  set K := |d| + 1
  have hK : 0 < K := by positivity
  have hsmall : ∀ᶠ t in 𝓝[>] (0 : ℝ), t < a0 * c / K ^ 2 :=
    nhdsWithin_le_nhds (gt_mem_nhds (by positivity))
  have hev' : ∀ᶠ t in 𝓝[>] (0 : ℝ), ‖h t - h 0 - (t - 0) • deriv h 0‖ ≤ 1 * ‖t - 0‖ :=
    nhdsWithin_le_nhds hev
  have hpos : ∀ᶠ t in 𝓝[>] (0 : ℝ), 0 < t := self_mem_nhdsWithin
  obtain ⟨t, ht1, ht2, ht3⟩ := (hev'.and (hpos.and hsmall)).exists
  have hb : f t ≤ K * t := by
    rw [← hf t ht2]
    simp only [sub_zero, h00, smul_eq_mul, Real.norm_eq_abs, one_mul] at ht1
    rw [abs_of_pos ht2] at ht1
    have := (abs_le.mp ht1).2
    have : t * d ≤ |d| * t := by nlinarith [le_abs_self d]
    simp only [K]; nlinarith
  have hf0 : 0 ≤ f t := by
    simp only [f]; have : 0 ≤ nuB (c * t / a0) := by unfold nuB; positivity
    have : 0 < c * t := mul_pos hc ht2
    positivity
  have h1 := hfsq t ht2
  have h2 : f t ^ 2 ≤ K ^ 2 * t ^ 2 := by rw [← mul_pow]; exact pow_le_pow_left₀ hf0 hb 2
  have h3 : a0 * c ≤ K ^ 2 * t := by nlinarith
  have h4 : K ^ 2 * t < a0 * c := by rw [lt_div_iff₀ (by positivity)] at ht3; linarith
  linarith

/-! ## Z5: the nulls of g_N lie in a bounded ball -/

theorem gN_ne_zero_far {G R : ℝ} {rho : E3 → ℝ} (hr : Continuous rho) (hR : 0 < R)
    (hsupp : tsupport rho ⊆ closedBall 0 R) (hcom : ∫ y, rho y • y = 0) (hGM : 0 < G * ∫ y, rho y)
    {x : E3} (hx : 2 * R ≤ ‖x‖) (hbig : 603 * |G| * (∫ y, |rho y|) * R ^ 2 / (G * ∫ y, rho y) < ‖x‖ ^ 2) :
    gN G rho x ≠ 0 := by
  intro h0
  have hxpos : 0 < ‖x‖ := by linarith
  have hQ := gN_multipole (G := G) hr hR hsupp hcom hx
  rw [h0, zero_sub, norm_neg, gpm_norm hGM (norm_pos_iff.mp hxpos)] at hQ
  rw [div_lt_iff₀ hGM] at hbig
  have : G * (∫ y, rho y) / ‖x‖ ^ 2 ≤ 603 * |G| * (∫ y, |rho y|) * R ^ 2 / ‖x‖ ^ 4 := hQ
  rw [div_le_div_iff₀ (by positivity) (by positivity)] at this
  have hx2 : 0 < ‖x‖ ^ 2 := by positivity
  nlinarith


/-! ## Z2: a zero-monopole source has a potential that decays faster than 1/|x| -/

theorem newtonPot_zero_monopole (G : ℝ) {rho : E3 → ℝ} (hr : Continuous rho) (hc : HasCompactSupport rho)
    (hzero : ∫ y, rho y = 0) :
    Tendsto (fun x => ‖x‖ * newtonPot G rho x) (cocompact E3) (𝓝 0) := by
  obtain ⟨R0, hR0⟩ := hc.isCompact.isBounded.subset_closedBall (0 : E3)
  set R := max R0 0
  have hR0R : R0 ≤ R := le_max_left _ _
  have hR : 0 ≤ R := le_max_right _ _
  set M := ∫ t, |rho t|
  have hrc : ∀ x : E3, Continuous (fun t => rho (x - t)) := fun x => hr.comp (continuous_const.sub continuous_id)
  have hrefl : ∀ x : E3, HasCompactSupport (fun t => rho (x - t)) := fun x => by
    have := hc.comp_homeomorph ((Homeomorph.neg E3).trans (Homeomorph.addLeft x))
    convert this using 1
    funext u; simp [sub_eq_add_neg]
  have hbound : ∀ x : E3, 2 * R + 1 ≤ ‖x‖ → |newtonPot G rho x| ≤ |G| * (2 * R * M / ‖x‖ ^ 2) := by
    intro x hx
    have hxpos : 0 < ‖x‖ := by linarith
    -- where rho (x - t) != 0, |t| >= |x|/2 and ||t| - |x|| <= R
    have hgeo : ∀ t, rho (x - t) ≠ 0 → ‖x‖ / 2 ≤ ‖t‖ ∧ |‖x‖ - ‖t‖| ≤ R := by
      intro t h0
      have hs : x - t ∈ closedBall (0 : E3) R0 := hR0 (subset_tsupport _ h0)
      rw [mem_closedBall, dist_zero_right] at hs
      refine ⟨?_, ?_⟩
      · have := norm_add_le t (x - t); rw [add_sub_cancel] at this; linarith
      · exact (abs_norm_sub_norm_le x t).trans (by linarith)
    have hIa : Integrable (fun t => |rho (x - t)|) :=
      (hrc x).abs.integrable_of_hasCompactSupport (hrefl x).abs
    have hI1 : Integrable (fun t => ‖t‖⁻¹ * rho (x - t)) := by
      refine Integrable.mono' (hIa.const_mul (2 / ‖x‖)) ((measurable_norm.inv.aestronglyMeasurable).mul
        (hrc x).aestronglyMeasurable) (Eventually.of_forall fun t => ?_)
      rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (inv_nonneg.mpr (norm_nonneg t))]
      by_cases h0 : rho (x - t) = 0
      · simp [h0]
      · apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
        have ht := (hgeo t h0).1
        have htpos : 0 < ‖t‖ := by linarith
        rw [inv_eq_one_div, div_le_div_iff₀ htpos hxpos]; linarith
    have hI2 : Integrable (fun t => ‖x‖⁻¹ * rho (x - t)) :=
      ((hrc x).integrable_of_hasCompactSupport (hrefl x)).const_mul _
    have hz : ∫ t, ‖x‖⁻¹ * rho (x - t) = 0 := by
      rw [integral_const_mul, integral_sub_left_eq_self rho volume x, hzero, mul_zero]
    have hsplit : ∫ t, ‖t‖⁻¹ * rho (x - t) = ∫ t, (‖t‖⁻¹ - ‖x‖⁻¹) * rho (x - t) := by
      have e : (fun t => (‖t‖⁻¹ - ‖x‖⁻¹) * rho (x - t)) =
          fun t => ‖t‖⁻¹ * rho (x - t) - ‖x‖⁻¹ * rho (x - t) := by funext t; ring
      rw [e, integral_sub hI1 hI2, hz, sub_zero]
    have hle : ‖∫ t, (‖t‖⁻¹ - ‖x‖⁻¹) * rho (x - t)‖ ≤ ∫ t, 2 * R / ‖x‖ ^ 2 * |rho (x - t)| := by
      apply norm_integral_le_of_norm_le (hIa.const_mul _)
      refine Eventually.of_forall (fun t => ?_)
      rw [Real.norm_eq_abs, abs_mul]
      by_cases h0 : rho (x - t) = 0
      · simp [h0]
      · apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
        obtain ⟨ht, hd⟩ := hgeo t h0
        have htpos : 0 < ‖t‖ := by linarith
        have e : ‖t‖⁻¹ - ‖x‖⁻¹ = (‖x‖ - ‖t‖) / (‖t‖ * ‖x‖) := by field_simp
        rw [e, abs_div, abs_of_pos (mul_pos htpos hxpos), div_le_div_iff₀ (mul_pos htpos hxpos) (by positivity)]
        have : ‖x‖ ^ 2 ≤ 2 * (‖t‖ * ‖x‖) := by nlinarith
        nlinarith [abs_nonneg (‖x‖ - ‖t‖)]
    have hM : ∫ t, 2 * R / ‖x‖ ^ 2 * |rho (x - t)| = 2 * R * M / ‖x‖ ^ 2 := by
      rw [integral_const_mul, integral_sub_left_eq_self (fun t => |rho t|) volume x]; ring
    rw [newtonPot, convolution_def]
    simp only [ContinuousLinearMap.lsmul_apply, smul_eq_mul]
    rw [abs_mul, abs_neg]
    apply mul_le_mul_of_nonneg_left _ (abs_nonneg G)
    rw [hsplit, ← hM, ← Real.norm_eq_abs]; exact hle
  have hlim : Tendsto (fun x : E3 => |G| * (2 * R * M) / ‖x‖) (cocompact E3) (𝓝 0) := by
    have := (tendsto_norm_cocompact_atTop (E := E3)).inv_tendsto_atTop.const_mul (|G| * (2 * R * M))
    simpa [div_eq_mul_inv] using this
  apply squeeze_zero_norm' _ hlim
  filter_upwards [(tendsto_norm_cocompact_atTop (E := E3)).eventually (eventually_ge_atTop (2 * R + 1))]
    with x hx
  have hxpos : 0 < ‖x‖ := by linarith
  rw [Real.norm_eq_abs, abs_mul, abs_norm]
  calc ‖x‖ * |newtonPot G rho x| ≤ ‖x‖ * (|G| * (2 * R * M / ‖x‖ ^ 2)) :=
        mul_le_mul_of_nonneg_left (hbound x hx) (norm_nonneg x)
    _ = |G| * (2 * R * M) / ‖x‖ := by field_simp


/-! ## Z3: the vector-form potential of W is well defined -/

/-- The local kernel |z|^-2 on the closed unit ball. -/
noncomputable def k2loc (z : E3) : ℝ := Set.indicator (closedBall (0 : E3) 1) (fun z => ‖z‖ ^ (-(2 : ℝ))) z

theorem k2loc_integrable : Integrable k2loc := by
  have hli : LocallyIntegrable (fun z : E3 => ‖z‖ ^ (-(2 : ℝ))) volume := by
    refine locallyIntegrable_of_norm_le_rpow (C := 1) (α := 2) (by simp) (by simp; norm_num) ?_ ?_
    · refine Eventually.of_forall (fun z => ?_)
      rw [one_mul, Real.norm_eq_abs, abs_of_nonneg (Real.rpow_nonneg (norm_nonneg z) _)]
    · exact (measurable_norm.pow_const _).aestronglyMeasurable
  exact (integrable_indicator_iff measurableSet_closedBall).mpr
    (hli.integrableOn_isCompact (isCompact_closedBall 0 1))

/-- Z3's pointwise bound. -/
theorem phiW_pointwise {W : E3 → E3} {C : ℝ} (hC : 0 ≤ C) (hdec : ∀ y, ‖W y‖ ≤ C / (1 + ‖y‖) ^ 3) (x y : E3) :
    ‖inner ℝ (W y) (x - y) / ‖x - y‖ ^ 3‖ ≤
      C * k2loc (x - y) + C * (2 + ‖x‖) ^ 2 * (1 + ‖y‖) ^ (-(5 : ℝ)) := by
  set r := ‖x - y‖
  have hb : 0 < 1 + ‖y‖ := by positivity
  have hk : 0 ≤ k2loc (x - y) := by
    unfold k2loc; exact Set.indicator_nonneg (fun z _ => Real.rpow_nonneg (norm_nonneg z) _) _
  have hf0 : 0 ≤ (1 + ‖y‖) ^ (-(5 : ℝ)) := Real.rpow_nonneg hb.le _
  have hWy : ‖W y‖ ≤ C := by
    refine (hdec y).trans ?_
    rw [div_le_iff₀ (by positivity)]
    have : 1 ≤ (1 + ‖y‖) ^ 3 := one_le_pow₀ (by linarith [norm_nonneg y])
    nlinarith
  rcases eq_or_lt_of_le (norm_nonneg (x - y)) with h0 | hpos
  · have hz : inner ℝ (W y) (x - y) / r ^ 3 = 0 := by rw [show r = 0 from h0.symm]; simp
    rw [hz, norm_zero]
    exact add_nonneg (mul_nonneg hC hk) (by positivity)
  have hnum : ‖inner ℝ (W y) (x - y) / r ^ 3‖ ≤ ‖W y‖ / r ^ 2 := by
    rw [Real.norm_eq_abs, abs_div, abs_of_pos (pow_pos hpos 3), div_le_div_iff₀ (pow_pos hpos 3) (pow_pos hpos 2)]
    have := abs_real_inner_le_norm (W y) (x - y)
    have : |inner ℝ (W y) (x - y)| * r ^ 2 ≤ ‖W y‖ * r * r ^ 2 := by gcongr
    nlinarith [pow_pos hpos 2]
  refine hnum.trans ?_
  by_cases h1 : r ≤ 1
  · have hk' : k2loc (x - y) = r ^ (-(2 : ℝ)) := by
      unfold k2loc; rw [Set.indicator_of_mem (by rw [mem_closedBall, dist_zero_right]; exact h1)]
    have : ‖W y‖ / r ^ 2 ≤ C * k2loc (x - y) := by
      rw [hk', Real.rpow_neg (norm_nonneg _), ← div_eq_mul_inv]
      rw [show (r : ℝ) ^ (2 : ℝ) = r ^ 2 by norm_cast]
      exact div_le_div_of_nonneg_right hWy (by positivity)
    have : 0 ≤ C * (2 + ‖x‖) ^ 2 * (1 + ‖y‖) ^ (-(5 : ℝ)) := by positivity
    linarith
  · push Not at h1
    have hy : 1 + ‖y‖ ≤ (2 + ‖x‖) * r := by
      have := norm_le_norm_add_norm_sub' y x
      have : ‖y‖ ≤ ‖x‖ + r := by
        have := norm_sub_rev x y
        have := norm_le_insert' y x; nlinarith [norm_sub_rev y x]
      nlinarith [norm_nonneg x]
    have e5 : (1 + ‖y‖) ^ (-(5 : ℝ)) = 1 / (1 + ‖y‖) ^ 5 := by
      rw [Real.rpow_neg hb.le, one_div]; norm_cast
    have key : ‖W y‖ / r ^ 2 ≤ C * (2 + ‖x‖) ^ 2 * (1 + ‖y‖) ^ (-(5 : ℝ)) := by
      rw [e5]
      have h3 : ‖W y‖ ≤ C / (1 + ‖y‖) ^ 3 := hdec y
      have hr2 : 1 / r ^ 2 ≤ (2 + ‖x‖) ^ 2 / (1 + ‖y‖) ^ 2 := by
        rw [div_le_div_iff₀ (by positivity) (by positivity)]
        have := pow_le_pow_left₀ hb.le hy 2
        nlinarith
      calc ‖W y‖ / r ^ 2 = ‖W y‖ * (1 / r ^ 2) := by ring
        _ ≤ C / (1 + ‖y‖) ^ 3 * ((2 + ‖x‖) ^ 2 / (1 + ‖y‖) ^ 2) := by gcongr
        _ = C * (2 + ‖x‖) ^ 2 * (1 / (1 + ‖y‖) ^ 5) := by field_simp
    have : 0 ≤ C * k2loc (x - y) := mul_nonneg hC hk
    linarith

/-- Z3: for W continuous with |W(y)| <= C/(1 + |y|)^3, the integrand of Phi_W(x) = (1/4 pi) integral
W(y).(x - y)/|x - y|^3 dy is integrable at every x. -/
theorem phiW_integrable {W : E3 → E3} (hW : Continuous W) {C : ℝ} (hC : 0 ≤ C)
    (hdec : ∀ y, ‖W y‖ ≤ C / (1 + ‖y‖) ^ 3) (x : E3) :
    Integrable (fun y => inner ℝ (W y) (x - y) / ‖x - y‖ ^ 3) := by
  have hloc : Integrable (fun y => k2loc (x - y)) := (integrable_comp_sub_left k2loc x).mpr k2loc_integrable
  have hfar : Integrable (fun y : E3 => (1 + ‖y‖) ^ (-(5 : ℝ))) := integrable_one_add_norm (by simp; norm_num)
  refine Integrable.mono' ((hloc.const_mul C).add (hfar.const_mul (C * (2 + ‖x‖) ^ 2))) ?_ ?_
  · exact ((hW.inner (continuous_const.sub continuous_id)).measurable.div
      ((continuous_const.sub continuous_id).norm.pow 3).measurable).aestronglyMeasurable
  · exact Eventually.of_forall (fun y => by simpa [mul_assoc] using phiW_pointwise hC hdec x y)

/-! ## Z4: the weak equation -/

theorem kEps_fderiv {eps : ℝ} (he : 0 < eps) (t v : E3) :
    fderiv ℝ (kEps eps) t v = -(inner ℝ t v) * (‖t‖ ^ 2 + eps ^ 2) ^ (-(3 : ℝ) / 2) := by
  have h := ((hasStrictFDerivAt_norm_sq t).hasFDerivAt.add_const (eps ^ 2)).rpow_const
    (p := -(1 : ℝ) / 2) (Or.inl (by positivity))
  have e : kEps eps = fun x : E3 => (‖x‖ ^ 2 + eps ^ 2) ^ (-(1 : ℝ) / 2) := rfl
  rw [e, h.fderiv]
  simp only [ContinuousLinearMap.smul_apply, smul_eq_mul, innerSL_apply_apply, two_smul,
    ContinuousLinearMap.add_apply]
  rw [show -(1 : ℝ) / 2 - 1 = -(3 : ℝ) / 2 by norm_num]
  ring

/-- psi C^3 with compact support: lap3 psi is C^1 with compact support. -/
theorem lap3_C1 {psi : E3 → ℝ} (hp : ContDiff ℝ 3 psi) (hc : HasCompactSupport psi) :
    ContDiff ℝ 1 (lap3 psi) ∧ HasCompactSupport (lap3 psi) := by
  have hp2 : ContDiff ℝ 2 psi := hp.of_le (by norm_num)
  have hD : ∀ i, ContDiff ℝ 1 (Dv (Dv psi (ax i)) (ax i)) := fun i =>
    Dv_contDiff (m := 1) (Dv_contDiff (m := 2) hp (ax i)) (ax i)
  have hDc : ∀ i, HasCompactSupport (Dv (Dv psi (ax i)) (ax i)) := fun i => Dv_compact (Dv_compact hc (ax i)) (ax i)
  have hlap : lap3 psi = fun x => Dv (Dv psi (ax 0)) (ax 0) x + Dv (Dv psi (ax 1)) (ax 1) x
      + Dv (Dv psi (ax 2)) (ax 2) x := by
    funext x; rw [lap3_eq hp2 x, Fin.sum_univ_three]
  rw [hlap]
  exact ⟨((hD 0).add (hD 1)).add (hD 2), ((hDc 0).add (hDc 1)).add (hDc 2)⟩

/-- K * lap3 psi = -4 pi psi everywhere. -/
theorem convK_lap (psi : E3 → ℝ) (hp : ContDiff ℝ 2 psi) (hc : HasCompactSupport psi) (z : E3) :
    convK (lap3 psi) z = -(4 * Real.pi * psi z) := by
  rw [convK_apply]
  have hpsi : ContDiff ℝ 2 (fun u => psi (z - u)) := hp.comp (contDiff_const.sub contDiff_id)
  have hpsic : HasCompactSupport (fun u => psi (z - u)) := by
    have := hc.comp_homeomorph ((Homeomorph.neg E3).trans (Homeomorph.addLeft z))
    convert this using 1
    funext u; simp [sub_eq_add_neg]
  have key := kernel_lap_identity hpsi hpsic
  have e : (fun t => Kn t * lap3 psi (z - t)) = fun t => ‖t‖⁻¹ * lap3 (fun u => psi (z - u)) t := by
    funext t; rw [lap3_reflect]; rfl
  rw [e, key]; simp

/-- Z4a: integral <t, v>/|t|^3 lap3 psi (y - t) dt = 4 pi D_v psi (y) (psi C^3, compact support). -/
theorem grad_kernel_identity {psi : E3 → ℝ} (hp : ContDiff ℝ 3 psi) (hc : HasCompactSupport psi) (y v : E3) :
    ∫ t, inner ℝ t v / ‖t‖ ^ 3 * lap3 psi (y - t) = 4 * Real.pi * fderiv ℝ psi y v := by
  have hp2 : ContDiff ℝ 2 psi := hp.of_le (by norm_num)
  obtain ⟨hphi, hphic⟩ := lap3_C1 hp hc
  set phi := lap3 psi
  -- (2) K * D_v phi = -4 pi D_v psi
  have hder : convK (Dv phi v) y = -(4 * Real.pi * fderiv ℝ psi y v) := by
    have h1 := congrFun (convK_line_deriv hphi hphic y v) 0
    simp only [zero_smul, add_zero] at h1
    have e : (fun t : ℝ => convK phi (y + t • v)) = fun t => -(4 * Real.pi) * psi (y + t • v) := by
      funext t; rw [convK_lap psi hp2 hc]; ring
    rw [e] at h1
    have h2 := congrFun (line_deriv (hp2.differentiable (by norm_num)) y v) 0
    simp only [zero_smul, add_zero] at h2
    rw [← h1, deriv_const_mul_field']; beta_reduce; rw [h2]; simp only [Dv]; ring
  -- (3) integration by parts against k_eps
  have hcr : HasCompactSupport (fun t => phi (y - t)) := by
    have := hphic.comp_homeomorph ((Homeomorph.neg E3).trans (Homeomorph.addLeft y))
    convert this using 1
    funext u; simp [sub_eq_add_neg]
  have hDcr : HasCompactSupport (fun t => Dv phi v (y - t)) := by
    have := (Dv_compact hphic v).comp_homeomorph ((Homeomorph.neg E3).trans (Homeomorph.addLeft y))
    convert this using 1
    funext u; simp [sub_eq_add_neg]
  have hDvc : Continuous (Dv phi v) := (Dv_contDiff (m := 0) (by simpa using hphi) v).continuous
  have hg : ContDiff ℝ 1 (fun t => phi (y - t)) := hphi.comp (contDiff_const.sub contDiff_id)
  have hgd : ∀ t, fderiv ℝ (fun t => phi (y - t)) t v = -Dv phi v (y - t) := by
    intro t
    have hd : HasFDerivAt (fun t => phi (y - t)) ((fderiv ℝ phi (y - t)).comp (-(ContinuousLinearMap.id ℝ E3))) t :=
      ((hphi.differentiable one_ne_zero) (y - t)).hasFDerivAt.comp t
        ((hasFDerivAt_id t).const_sub y)
    rw [hd.fderiv]; simp [Dv]
  have hibp : ∀ eps : ℝ, 0 < eps → ∫ t, kEps eps t * Dv phi v (y - t)
      = ∫ t, (-(inner ℝ t v) * (‖t‖ ^ 2 + eps ^ 2) ^ (-(3 : ℝ) / 2)) * phi (y - t) := by
    intro eps he
    have hk : ContDiff ℝ 2 (kEps eps) := kEps_contDiff he
    have hk1 : Continuous (fun t => fderiv ℝ (kEps eps) t v) :=
      (hk.continuous_fderiv (by norm_num)).clm_apply continuous_const
    have I : ∀ {a b : E3 → ℝ}, Continuous a → Continuous b → HasCompactSupport b →
        Integrable (fun t => a t * b t) := fun ha hb hcb =>
      (ha.mul hb).integrable_of_hasCompactSupport (hcb.mul_left)
    have hgdc : Continuous (fun t => fderiv ℝ (fun t => phi (y - t)) t v) := by
      simp_rw [hgd]; exact (hDvc.comp (continuous_const.sub continuous_id)).neg
    have hgdcs : HasCompactSupport (fun t => fderiv ℝ (fun t => phi (y - t)) t v) := by
      simp_rw [hgd]; exact hDcr.neg
    have step := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (f := kEps eps)
      (g := fun t => phi (y - t)) (v := v)
      (I hk1 hg.continuous hcr) (I hk.continuous hgdc hgdcs) (I hk.continuous hg.continuous hcr)
      (fun x _ => (hk.differentiable (by norm_num)) x) (fun x _ => (hg.differentiable one_ne_zero) x)
    simp_rw [hgd, kEps_fderiv he] at step
    have e1 : (fun t => kEps eps t * -Dv phi v (y - t)) = fun t => -(kEps eps t * Dv phi v (y - t)) := by
      funext t; ring
    rw [e1, integral_neg] at step
    linarith
  -- (4) limits
  have hL : Tendsto (fun eps => ∫ t, kEps eps t * Dv phi v (y - t)) (𝓝[>] 0)
      (𝓝 (-(4 * Real.pi * fderiv ℝ psi y v))) := by
    have := remove_reg (phi := fun t => Dv phi v (y - t)) (hDvc.comp (continuous_const.sub continuous_id)) hDcr
    rw [← hder, convK_apply]; simpa [Kn] using this
  have hR : Tendsto (fun eps => ∫ t, (-(inner ℝ t v) * (‖t‖ ^ 2 + eps ^ 2) ^ (-(3 : ℝ) / 2)) * phi (y - t))
      (𝓝[>] 0) (𝓝 (∫ t, -(inner ℝ t v / ‖t‖ ^ 3 * phi (y - t)))) := by
    have hli : LocallyIntegrable (fun z : E3 => ‖z‖ ^ (-(2 : ℝ))) volume := by
      refine locallyIntegrable_of_norm_le_rpow (C := 1) (α := 2) (by simp) (by simp; norm_num) ?_ ?_
      · refine Eventually.of_forall (fun z => ?_)
        rw [one_mul, Real.norm_eq_abs, abs_of_nonneg (Real.rpow_nonneg (norm_nonneg z) _)]
      · exact (measurable_norm.pow_const _).aestronglyMeasurable
    have hbound : Integrable (fun t : E3 => ‖v‖ * (‖t‖ ^ (-(2 : ℝ)) * |phi (y - t)|)) := by
      have := hli.integrable_smul_right_of_hasCompactSupport (hphi.continuous.comp
        (continuous_const.sub continuous_id)).abs hcr.abs
      exact (by simpa using this : Integrable (fun t : E3 => ‖t‖ ^ (-(2 : ℝ)) * |phi (y - t)|)).const_mul _
    apply tendsto_integral_filter_of_dominated_convergence
      (fun t => ‖v‖ * (‖t‖ ^ (-(2 : ℝ)) * |phi (y - t)|))
    · filter_upwards [self_mem_nhdsWithin] with eps he
      have he' : (0 : ℝ) < eps := he
      exact (((continuous_id.inner continuous_const).neg.mul (((continuous_norm.pow 2).add continuous_const).rpow_const
        (fun x => Or.inl (ne_of_gt (add_pos_of_nonneg_of_pos (sq_nonneg _) (pow_pos he' 2)))))).mul
        (hphi.continuous.comp (continuous_const.sub continuous_id))).aestronglyMeasurable
    · filter_upwards [self_mem_nhdsWithin] with eps he
      filter_upwards [ae_ne_zero] with t ht
      have he' : (0 : ℝ) < eps := he
      have hn : 0 < ‖t‖ := norm_pos_iff.mpr ht
      rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_neg]
      have h1 : |inner ℝ t v| ≤ ‖t‖ * ‖v‖ := abs_real_inner_le_norm t v
      have h2 : |(‖t‖ ^ 2 + eps ^ 2) ^ (-(3 : ℝ) / 2)| ≤ (‖t‖ ^ 2) ^ (-(3 : ℝ) / 2) := by
        rw [abs_of_nonneg (by positivity)]
        exact Real.rpow_le_rpow_of_nonpos (by positivity) (by nlinarith) (by norm_num)
      have h3 : ‖t‖ * (‖t‖ ^ 2) ^ (-(3 : ℝ) / 2) = ‖t‖ ^ (-(2 : ℝ)) := by
        rw [← Real.rpow_natCast, ← Real.rpow_mul hn.le]
        rw [show ((2 : ℕ) : ℝ) * (-(3 : ℝ) / 2) = -3 by norm_num]
        rw [show ‖t‖ ^ (-(2 : ℝ)) = ‖t‖ ^ ((1 : ℝ) + (-3)) by norm_num, Real.rpow_add hn, Real.rpow_one]
      calc |inner ℝ t v| * |(‖t‖ ^ 2 + eps ^ 2) ^ (-(3 : ℝ) / 2)| * |phi (y - t)|
          ≤ (‖t‖ * ‖v‖) * (‖t‖ ^ 2) ^ (-(3 : ℝ) / 2) * |phi (y - t)| := by gcongr
        _ = ‖v‖ * ((‖t‖ * (‖t‖ ^ 2) ^ (-(3 : ℝ) / 2)) * |phi (y - t)|) := by ring
        _ = ‖v‖ * (‖t‖ ^ (-(2 : ℝ)) * |phi (y - t)|) := by rw [h3]
    · exact hbound
    · filter_upwards [ae_ne_zero] with t ht
      have hn : 0 < ‖t‖ := norm_pos_iff.mpr ht
      have hc0 : ContinuousAt (fun eps : ℝ => (‖t‖ ^ 2 + eps ^ 2) ^ (-(3 : ℝ) / 2)) 0 :=
        ((continuous_const.add (continuous_pow 2)).continuousAt).rpow_const
          (Or.inl (by show ‖t‖ ^ 2 + (0 : ℝ) ^ 2 ≠ 0; positivity))
      have e : (‖t‖ ^ 2 + (0 : ℝ) ^ 2) ^ (-(3 : ℝ) / 2) = 1 / ‖t‖ ^ 3 := by
        rw [zero_pow two_ne_zero, add_zero, ← Real.rpow_natCast, ← Real.rpow_mul hn.le,
          show ((2 : ℕ) : ℝ) * (-(3 : ℝ) / 2) = -((3 : ℕ) : ℝ) by norm_num, Real.rpow_neg hn.le,
          Real.rpow_natCast, one_div]
      have := ((hc0.tendsto.mono_left (nhdsWithin_le_nhds (s := Set.Ioi (0 : ℝ)))).const_mul (-(inner ℝ t v))).mul_const (phi (y - t))
      rw [e] at this
      convert this using 2; ring
  have huniq := tendsto_nhds_unique hR (hL.congr' (by
    filter_upwards [self_mem_nhdsWithin] with eps he; exact hibp eps he))
  rw [integral_neg] at huniq
  linarith


theorem k2loc_neg (z : E3) : k2loc (-z) = k2loc z := by
  unfold k2loc
  by_cases h : z ∈ closedBall (0 : E3) 1
  · have h' : -z ∈ closedBall (0 : E3) 1 := by rw [mem_closedBall, dist_zero_right, norm_neg]; simpa using h
    rw [Set.indicator_of_mem h, Set.indicator_of_mem h', norm_neg]
  · have h' : -z ∉ closedBall (0 : E3) 1 := by rw [mem_closedBall, dist_zero_right, norm_neg]; simpa using h
    rw [Set.indicator_of_notMem h, Set.indicator_of_notMem h']

/-- The vector-form potential Phi_W(x) = (1/4 pi) integral W(y).(x - y)/|x - y|^3 dy. -/
noncomputable def PhiW (W : E3 → E3) (x : E3) : ℝ :=
  1 / (4 * Real.pi) * ∫ y, inner ℝ (W y) (x - y) / ‖x - y‖ ^ 3

/-- Z4: Phi_W solves lap Phi_W = div W weakly: integral Phi_W lap psi = -integral W . grad psi for every psi C^3
with compact support. -/
theorem phiW_weak {W : E3 → E3} (hW : Continuous W) {C : ℝ} (hC : 0 ≤ C)
    (hdec : ∀ y, ‖W y‖ ≤ C / (1 + ‖y‖) ^ 3) {psi : E3 → ℝ} (hp : ContDiff ℝ 3 psi) (hc : HasCompactSupport psi) :
    ∫ x, PhiW W x * lap3 psi x = -∫ y, fderiv ℝ psi y (W y) := by
  obtain ⟨hphi, hphic⟩ := lap3_C1 hp hc
  set phi := lap3 psi
  have hpc : Continuous phi := hphi.continuous
  set f : E3 → E3 → ℝ := fun x y => inner ℝ (W y) (x - y) / ‖x - y‖ ^ 3 * phi x
  -- integrability on the product, in the order (y, x)
  have hA : Integrable (fun x => |phi x|) := hpc.abs.integrable_of_hasCompactSupport hphic.abs
  have hB : Integrable (fun x => (2 + ‖x‖) ^ 2 * |phi x|) :=
    ((continuous_const.add continuous_norm).pow 2 |>.mul hpc.abs).integrable_of_hasCompactSupport hphic.abs.mul_left
  have hfar : Integrable (fun y : E3 => (1 + ‖y‖) ^ (-(5 : ℝ))) := integrable_one_add_norm (by simp; norm_num)
  have h1 : Integrable (fun q : E3 × E3 => |phi q.2| * k2loc (q.1 - q.2)) (volume.prod volume) := by
    have := hA.convolution_integrand (ContinuousLinearMap.mul ℝ ℝ) k2loc_integrable (μ := volume) (ν := volume)
    simpa using this
  have h2 : Integrable (fun q : E3 × E3 => (1 + ‖q.1‖) ^ (-(5 : ℝ)) * ((2 + ‖q.2‖) ^ 2 * |phi q.2|))
      (volume.prod volume) := hfar.mul_prod hB
  have hF : Integrable (fun q : E3 × E3 => f q.2 q.1) (volume.prod volume) := by
    refine Integrable.mono' ((h1.const_mul C).add (h2.const_mul C)) ?_ (Eventually.of_forall fun q => ?_)
    · exact ((((hW.comp continuous_fst).inner (continuous_snd.sub continuous_fst)).measurable.div
        ((continuous_snd.sub continuous_fst).norm.pow 3).measurable).mul
        (hpc.comp continuous_snd).measurable).aestronglyMeasurable
    · have hb := phiW_pointwise hC hdec q.2 q.1
      simp only [f, Pi.add_apply]
      rw [norm_mul, Real.norm_eq_abs (phi q.2)]
      have hk : k2loc (q.2 - q.1) = k2loc (q.1 - q.2) := by rw [← k2loc_neg, neg_sub]
      rw [hk] at hb
      calc _ ≤ (C * k2loc (q.1 - q.2) + C * (2 + ‖q.2‖) ^ 2 * (1 + ‖q.1‖) ^ (-(5 : ℝ))) * |phi q.2| :=
            mul_le_mul_of_nonneg_right hb (abs_nonneg _)
        _ = _ := by ring
  have hInt : Integrable (Function.uncurry f) (volume.prod volume) := hF.swap
  -- the inner integral
  have hinner : ∀ y, ∫ x, f x y = -(4 * Real.pi * fderiv ℝ psi y (W y)) := by
    intro y
    have hg := grad_kernel_identity hp hc y (W y)
    rw [← integral_sub_left_eq_self (fun t => inner ℝ t (W y) / ‖t‖ ^ 3 * lap3 psi (y - t)) volume y] at hg
    rw [← hg, ← integral_neg]
    congr 1; funext x
    simp only [f, phi, sub_sub_cancel]
    rw [real_inner_comm, ← neg_sub y x, inner_neg_left, norm_neg]; ring
  have hlhs : ∫ x, PhiW W x * phi x = 1 / (4 * Real.pi) * ∫ x, ∫ y, f x y := by
    rw [← integral_const_mul]
    congr 1; funext x
    simp only [PhiW, f]
    rw [mul_assoc, ← integral_mul_const]
  rw [hlhs, integral_integral_swap hInt]
  simp_rw [hinner]
  rw [integral_neg, integral_const_mul]
  field_simp

end DRV1
