import DRV1.Solve2

/-!
# DRV1 addendum A6: the QUMOND assembly

Lane DRV1, addendum A6 (criteria FROZEN_CRITERIA_A6.md, origin 1b9d8744f6). rho continuous, supported in the
closed R-ball (R > 0), centre of mass 0, G M > 0, a0 > 0.
* Y1 `gN_continuous`, `qumond_field_continuous`: g_N = Kv * rho is continuous (locally integrable kernel), so the
  QUMOND source field V(g_N) is continuous on R^3, nulls included.
* Y2 `Wr_continuous`, `Wr_decay`: with the uniform-ball monopole g_s = -G M x/max(R, |x|)^3 (`gs`, equal to g_pm for
  |x| >= R) the remainder W' = V(g_N) - V(g_s) is continuous with |W'(y)| <= C/(1 + |y|)^3.
* Y3 `PhiS_hasFDeriv`, `PhiS_contDiff`: Phi_s(x) = integral_0^|x| |V(g_s(s e))| ds is C^1 with gradient -V(g_s),
  the centre included.
* Y4 `PhiS_weak`: integral Phi_s lap psi = integral grad psi . V(g_s).
* Y5 `qumond_weak_solve`: P = Phi_W' - Phi_s satisfies integral P lap psi = -integral grad psi . V(g_N) for every psi
  C^3 with compact support: QUMOND's second solve holds weakly (A5's `phiW_weak` applied to W').
NOT CLOSED BY THIS: the action's own 3-D field equation is AQUAL's div(mu grad phi) = 4 pi G rho (S2b), whose 3-D
existence needs the direct method (Sobolev spaces, not in Mathlib); densities without compact support.
-/

open MeasureTheory Filter Topology Metric
open scoped Convolution

namespace DRV1

/-! ## Y1: g_N is continuous -/

theorem Kv_locInt : LocallyIntegrable Kv volume := by
  refine locallyIntegrable_of_norm_le_rpow (C := 1) (α := 2) (by simp) (by simp; norm_num) ?_ ?_
  · refine Eventually.of_forall (fun t => ?_)
    rw [one_mul]
    rcases eq_or_ne t 0 with h | h
    · subst h; simp [Kv]
    · have hn : 0 < ‖t‖ := norm_pos_iff.mpr h
      rw [Kv, norm_smul, Real.norm_eq_abs, abs_of_pos (by positivity), Real.rpow_neg hn.le,
        show ‖t‖ ^ (2 : ℝ) = ‖t‖ ^ 2 by norm_cast]
      field_simp; ring_nf; rfl
  · exact ((measurable_norm.pow_const 3).inv.smul measurable_id).aestronglyMeasurable

theorem gN_continuous (G : ℝ) {rho : E3 → ℝ} (hr : Continuous rho) (hc : HasCompactSupport rho) :
    Continuous (gN G rho) := by
  set L : E3 →L[ℝ] ℝ →L[ℝ] E3 := (ContinuousLinearMap.lsmul ℝ ℝ : ℝ →L[ℝ] E3 →L[ℝ] E3).flip
  have hcv := hc.continuous_convolution_right L Kv_locInt hr
  have e : gN G rho = fun x => -G • (Kv ⋆[L, volume] rho) x := by
    funext x
    rw [gN, convolution_def]
    congr 1
    have hL : ∀ t, L (Kv t) (rho (x - t)) = rho (x - t) • Kv t := by intro t; simp [L]
    simp_rw [hL]
    rw [← integral_sub_left_eq_self (fun t => rho (x - t) • Kv t) volume x]
    simp [sub_sub_cancel]
  rw [e]; exact hcv.const_smul (-G)

/-- Y1: the QUMOND source field V(g_N) is continuous on R^3, nulls included. -/
theorem qumond_field_continuous {G a0 : ℝ} (ha : 0 < a0) {rho : E3 → ℝ} (hr : Continuous rho)
    (hc : HasCompactSupport rho) : Continuous (fun x => phantomV a0 (gN G rho x)) :=
  (phantomV_continuous ha).comp (gN_continuous G hr hc)

/-! ## Y2: the regular-monopole remainder -/

/-- The uniform-ball monopole: -G M x / max(R, |x|)^3. -/
noncomputable def gs (G M R : ℝ) (x : E3) : E3 := -(G * M) • (max R ‖x‖ ^ 3)⁻¹ • x

theorem gs_continuous {G M R : ℝ} (hR : 0 < R) : Continuous (gs G M R) := by
  unfold gs
  have h : Continuous (fun x : E3 => (max R ‖x‖ ^ 3)⁻¹) := by
    refine ((continuous_const.max continuous_norm).pow 3).inv₀ (fun x => ?_)
    have : 0 < max R ‖x‖ := lt_max_of_lt_left hR
    exact pow_ne_zero 3 this.ne'
  exact (h.smul continuous_id).const_smul (-(G * M))

theorem gs_eq_gpm {G M R : ℝ} {x : E3} (hx : R ≤ ‖x‖) : gs G M R x = gpm G M x := by
  rw [gs, gpm, Kv, max_eq_right hx]

/-- The remainder W' = V(g_N) - V(g_s). -/
noncomputable def Wr (G a0 R : ℝ) (rho : E3 → ℝ) (x : E3) : E3 :=
  phantomV a0 (gN G rho x) - phantomV a0 (gs G (∫ y, rho y) R x)

theorem Wr_continuous {G a0 R : ℝ} (ha : 0 < a0) (hR : 0 < R) {rho : E3 → ℝ} (hr : Continuous rho)
    (hc : HasCompactSupport rho) : Continuous (Wr G a0 R rho) :=
  (qumond_field_continuous ha hr hc).sub ((phantomV_continuous ha).comp (gs_continuous hR))

/-- Y2: |W'(y)| <= C/(1 + |y|)^3 everywhere. -/
theorem Wr_decay {G a0 R : ℝ} (ha : 0 < a0) (hR : 0 < R) {rho : E3 → ℝ} (hr : Continuous rho)
    (hsupp : tsupport rho ⊆ closedBall 0 R) (hcom : ∫ y, rho y • y = 0) (hGM : 0 < G * ∫ y, rho y) :
    ∃ C, 0 ≤ C ∧ ∀ y, ‖Wr G a0 R rho y‖ ≤ C / (1 + ‖y‖) ^ 3 := by
  have hc : HasCompactSupport rho := (isCompact_closedBall 0 R).of_isClosed_subset (isClosed_tsupport _) hsupp
  set R1 := max (2 * R) 1
  have hR1 : 1 ≤ R1 := le_max_right _ _
  obtain ⟨B, hB⟩ := (isCompact_closedBall (0 : E3) R1).exists_bound_of_continuousOn
    (Wr_continuous ha hR hr hc).continuousOn
  set E := 603 * |G| * (∫ y, |rho y|) * R ^ 2
  set E2 := 2 * Real.sqrt (a0 / (G * ∫ y, rho y)) * E
  have hE : 0 ≤ E := by positivity
  have hE2 : 0 ≤ E2 := by positivity
  have hB0 : 0 ≤ B := (norm_nonneg _).trans (hB 0 (mem_closedBall_self (by linarith)))
  refine ⟨B * (1 + R1) ^ 3 + 8 * (E + E2), by positivity, fun y => ?_⟩
  have hy1 : 0 < 1 + ‖y‖ := by positivity
  rw [le_div_iff₀ (by positivity)]
  by_cases hy : ‖y‖ ≤ R1
  · have h1 := hB y (by rw [mem_closedBall, dist_zero_right]; exact hy)
    have h2 : (1 + ‖y‖) ^ 3 ≤ (1 + R1) ^ 3 := pow_le_pow_left₀ hy1.le (by linarith) 3
    have : ‖Wr G a0 R rho y‖ * (1 + ‖y‖) ^ 3 ≤ B * (1 + R1) ^ 3 := by
      calc _ ≤ B * (1 + ‖y‖) ^ 3 := mul_le_mul_of_nonneg_right h1 (by positivity)
        _ ≤ B * (1 + R1) ^ 3 := mul_le_mul_of_nonneg_left h2 hB0
    nlinarith
  · push Not at hy
    have hy2R : 2 * R ≤ ‖y‖ := le_trans (le_max_left _ _) hy.le
    have hyp : 1 ≤ ‖y‖ := le_trans hR1 hy.le
    have hyR : R ≤ ‖y‖ := by linarith
    have hW : Wr G a0 R rho y = phantomV a0 (gN G rho y) - phantomV a0 (gpm G (∫ y, rho y) y) := by
      rw [Wr, gs_eq_gpm hyR]
    have hd := phantom_remainder_decay hr hR hsupp hcom ha hGM hy2R
    rw [← hW] at hd
    have hn : 0 < ‖y‖ := by linarith
    have h4 : E / ‖y‖ ^ 4 ≤ E / ‖y‖ ^ 3 := by
      apply div_le_div_of_nonneg_left hE (by positivity)
      calc ‖y‖ ^ 3 = ‖y‖ ^ 3 * 1 := by ring
        _ ≤ ‖y‖ ^ 3 * ‖y‖ := mul_le_mul_of_nonneg_left hyp (by positivity)
        _ = ‖y‖ ^ 4 := by ring
    have hsum : ‖Wr G a0 R rho y‖ ≤ (E + E2) / ‖y‖ ^ 3 := by
      have : ‖Wr G a0 R rho y‖ ≤ E / ‖y‖ ^ 4 + E2 / ‖y‖ ^ 3 := hd
      rw [add_div]; linarith
    have h8 : (1 + ‖y‖) ^ 3 ≤ 8 * ‖y‖ ^ 3 := by
      have : 1 + ‖y‖ ≤ 2 * ‖y‖ := by linarith
      calc (1 + ‖y‖) ^ 3 ≤ (2 * ‖y‖) ^ 3 := pow_le_pow_left₀ hy1.le this 3
        _ = 8 * ‖y‖ ^ 3 := by ring
    have : ‖Wr G a0 R rho y‖ * (1 + ‖y‖) ^ 3 ≤ 8 * (E + E2) := by
      calc _ ≤ (E + E2) / ‖y‖ ^ 3 * (8 * ‖y‖ ^ 3) := mul_le_mul hsum h8 (by positivity) (by positivity)
        _ = 8 * (E + E2) := by field_simp
    have : 0 ≤ B * (1 + R1) ^ 3 := by positivity
    linarith


/-! ## Y3: the C^1 potential of the regular monopole -/

/-- The radial profile |V(g_s(s e))|. -/
noncomputable def fs (G M R a0 : ℝ) (s : ℝ) : ℝ := ‖phantomV a0 (gs G M R (s • ax 0))‖

/-- Phi_s(x) = integral_0^|x| fs. -/
noncomputable def PhiS (G M R a0 : ℝ) (x : E3) : ℝ := ∫ s in (0 : ℝ)..‖x‖, fs G M R a0 s

theorem fs_continuous {G M R a0 : ℝ} (ha : 0 < a0) (hR : 0 < R) : Continuous (fs G M R a0) :=
  ((phantomV_continuous ha).comp ((gs_continuous hR).comp (continuous_id.smul continuous_const))).norm

theorem gs_norm {G M R : ℝ} (hGM : 0 < G * M) (x : E3) : ‖gs G M R x‖ = G * M * ‖x‖ / max R ‖x‖ ^ 3 := by
  rw [gs, norm_smul, norm_smul, norm_neg, norm_inv, norm_pow, Real.norm_eq_abs, Real.norm_eq_abs,
    abs_of_pos hGM]
  rw [abs_of_nonneg (le_max_of_le_right (norm_nonneg x))]; ring

/-- V(g_s x) = -(|V(g_s x)|/|x|) x for x != 0 (V(g_s) points inward). -/
theorem Vgs_radial {G M R a0 : ℝ} (ha : 0 < a0) (hR : 0 < R) (hGM : 0 < G * M) {x : E3} (hx : x ≠ 0) :
    phantomV a0 (gs G M R x) = -(‖phantomV a0 (gs G M R x)‖ / ‖x‖) • x := by
  have hn : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have hm : 0 < max R ‖x‖ := lt_max_of_lt_left hR
  have hg : gs G M R x ≠ 0 := by
    rw [← norm_pos_iff, gs_norm hGM]; positivity
  have hnu : 0 ≤ nuB (‖gs G M R x‖ / a0) := by unfold nuB; positivity
  rw [phantomV, if_neg hg, norm_smul, Real.norm_eq_abs, abs_of_nonneg hnu, gs_norm hGM, gs, smul_smul, smul_smul]
  congr 1
  field_simp

theorem fs_norm_eq {G M R a0 : ℝ} (ha : 0 < a0) (hGM : 0 < G * M) (x : E3) :
    fs G M R a0 ‖x‖ = ‖phantomV a0 (gs G M R x)‖ := by
  unfold fs
  rw [phantomV_norm ha, phantomV_norm ha, gs_norm hGM, gs_norm hGM, norm_smul, ax_norm, Real.norm_eq_abs,
    abs_norm, mul_one]

/-- Y3: Phi_s has gradient -V(g_s) everywhere (x = 0 included). -/
theorem PhiS_hasFDeriv {G M R a0 : ℝ} (ha : 0 < a0) (hR : 0 < R) (hGM : 0 < G * M) (x : E3) :
    HasFDerivAt (PhiS G M R a0) (-(innerSL ℝ (phantomV a0 (gs G M R x)))) x := by
  have hfc := fs_continuous (G := G) (M := M) ha hR
  have hF : ∀ r, HasDerivAt (fun u => ∫ s in (0 : ℝ)..u, fs G M R a0 s) (fs G M R a0 r) r :=
    fun r => (hfc.integral_hasStrictDerivAt 0 r).hasDerivAt
  rcases eq_or_ne x 0 with h0 | hx
  · subst h0
    have hV0 : phantomV a0 (gs G M R 0) = 0 := by simp [gs, phantomV]
    rw [hV0, map_zero, neg_zero]
    have hf0 : fs G M R a0 0 = 0 := by simp [fs, gs, phantomV]
    have hlo := (hF 0).isLittleO
    rw [hf0] at hlo
    simp only [sub_zero, smul_zero, intervalIntegral.integral_same] at hlo
    rw [hasFDerivAt_iff_isLittleO_nhds_zero]
    simp only [zero_add, ContinuousLinearMap.zero_apply, sub_zero, PhiS, norm_zero,
      intervalIntegral.integral_same]
    have := hlo.comp_tendsto (continuous_norm.tendsto' (0 : E3) 0 norm_zero)
    exact Asymptotics.isLittleO_norm_right.mp (by simpa [Function.comp_def] using this)
  · have hr := radial_grad hx (hF ‖x‖)
    refine hr.congr_fderiv ?_
    ext v
    simp only [ContinuousLinearMap.smul_apply, smul_eq_mul, innerSL_apply_apply, ContinuousLinearMap.neg_apply]
    conv_rhs => rw [Vgs_radial ha hR hGM hx]
    rw [inner_smul_left, fs_norm_eq ha hGM]
    simp

theorem PhiS_contDiff {G M R a0 : ℝ} (ha : 0 < a0) (hR : 0 < R) (hGM : 0 < G * M) :
    ContDiff ℝ 1 (PhiS G M R a0) := by
  rw [contDiff_one_iff_fderiv]
  refine ⟨fun x => (PhiS_hasFDeriv ha hR hGM x).differentiableAt, ?_⟩
  have e : fderiv ℝ (PhiS G M R a0) = fun x => -(innerSL ℝ (phantomV a0 (gs G M R x))) :=
    funext fun x => (PhiS_hasFDeriv ha hR hGM x).fderiv
  rw [e]
  exact ((innerSL ℝ).continuous.comp ((phantomV_continuous ha).comp (gs_continuous hR))).neg


/-! ## Y4: the monopole's weak identity -/

theorem ax_basis (i : Fin 3) : (EuclideanSpace.basisFun (Fin 3) ℝ) i = ax i := by
  simp [ax]

theorem fderiv_basis_sum (L : E3 →L[ℝ] ℝ) (V : E3) :
    ∑ i : Fin 3, inner ℝ V (ax i) * L (ax i) = L V := by
  have h := (EuclideanSpace.basisFun (Fin 3) ℝ).sum_repr' V
  simp_rw [ax_basis] at h
  conv_rhs => rw [← h]
  rw [map_sum]
  refine Finset.sum_congr rfl (fun i _ => ?_)
  rw [map_smul, smul_eq_mul, real_inner_comm]

/-- Y4: integral Phi_s lap psi = integral grad psi . V(g_s) (psi C^3 with compact support). -/
theorem PhiS_weak {G M R a0 : ℝ} (ha : 0 < a0) (hR : 0 < R) (hGM : 0 < G * M) {psi : E3 → ℝ}
    (hp : ContDiff ℝ 3 psi) (hc : HasCompactSupport psi) :
    ∫ x, PhiS G M R a0 x * lap3 psi x = ∫ y, fderiv ℝ psi y (phantomV a0 (gs G M R y)) := by
  have hp2 : ContDiff ℝ 2 psi := hp.of_le (by norm_num)
  have hPhi := PhiS_contDiff (G := G) (M := M) ha hR hGM
  have hPc : Continuous (PhiS G M R a0) := hPhi.continuous
  have hVc : Continuous (fun y => phantomV a0 (gs G M R y)) := (phantomV_continuous ha).comp (gs_continuous hR)
  have hfd : ∀ t v, fderiv ℝ (PhiS G M R a0) t v = -inner ℝ (phantomV a0 (gs G M R t)) v := by
    intro t v; rw [(PhiS_hasFDeriv ha hR hGM t).fderiv]; simp
  have hp1 : ∀ i, ContDiff ℝ 1 (Dv psi (ax i)) := fun i => Dv_contDiff (m := 1) (hp.of_le (by norm_num)) (ax i)
  have hp0 : ∀ i, Continuous (Dv (Dv psi (ax i)) (ax i)) := fun i =>
    (Dv_contDiff (m := 0) (by simpa using hp1 i) (ax i)).continuous
  have hc1 : ∀ i, HasCompactSupport (Dv psi (ax i)) := fun i => Dv_compact hc (ax i)
  have hc2 : ∀ i, HasCompactSupport (Dv (Dv psi (ax i)) (ax i)) := fun i => Dv_compact (hc1 i) (ax i)
  have I : ∀ {a b : E3 → ℝ}, Continuous a → Continuous b → HasCompactSupport b →
      Integrable (fun t => a t * b t) := fun ha hb hcb =>
    (ha.mul hb).integrable_of_hasCompactSupport (hcb.mul_left)
  have hfdc : ∀ i, Continuous (fun t => fderiv ℝ (PhiS G M R a0) t (ax i)) := fun i => by
    simp_rw [hfd]; exact (hVc.inner continuous_const).neg
  have step : ∀ i, ∫ t, PhiS G M R a0 t * Dv (Dv psi (ax i)) (ax i) t
      = ∫ t, inner ℝ (phantomV a0 (gs G M R t)) (ax i) * Dv psi (ax i) t := by
    intro i
    have h := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (f := PhiS G M R a0) (g := Dv psi (ax i))
      (v := ax i) (I (hfdc i) (hp1 i).continuous (hc1 i)) (I hPc (hp0 i) (hc2 i)) (I hPc (hp1 i).continuous (hc1 i))
      (fun x _ => (hPhi.differentiable one_ne_zero) x) (fun x _ => ((hp1 i).differentiable one_ne_zero) x)
    simp_rw [hfd] at h
    change ∫ t, PhiS G M R a0 t * fderiv ℝ (Dv psi (ax i)) t (ax i) = _
    rw [h, ← integral_neg]
    congr 1; funext t; ring
  have I1 : ∀ i : Fin 3, Integrable (fun t => PhiS G M R a0 t * Dv (Dv psi (ax i)) (ax i) t) :=
    fun i => I hPc (hp0 i) (hc2 i)
  have I2 : ∀ i : Fin 3, Integrable (fun t => inner ℝ (phantomV a0 (gs G M R t)) (ax i) * Dv psi (ax i) t) :=
    fun i => I (hVc.inner continuous_const) (hp1 i).continuous (hc1 i)
  simp_rw [lap3_eq hp2, Finset.mul_sum]
  rw [integral_finsetSum _ (fun i _ => I1 i)]
  simp_rw [step]
  rw [← integral_finsetSum _ (fun i _ => I2 i)]
  congr 1; funext y
  exact fderiv_basis_sum (fderiv ℝ psi y) _


/-! ## Y5: the assembly -/

theorem phiW_prod_integrable {W : E3 → E3} (hW : Continuous W) {C : ℝ} (hC : 0 ≤ C)
    (hdec : ∀ y, ‖W y‖ ≤ C / (1 + ‖y‖) ^ 3) {psi : E3 → ℝ} (hp : ContDiff ℝ 3 psi) (hc : HasCompactSupport psi) :
    Integrable (Function.uncurry fun x y => inner ℝ (W y) (x - y) / ‖x - y‖ ^ 3 * lap3 psi x)
      (volume.prod volume) := by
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
  exact hInt


/-- Y5: QUMOND's second solve, weakly. With W' = V(g_N) - V(g_s), P = Phi_W' - Phi_s satisfies
integral P lap psi = -integral grad psi . V(g_N) for every psi C^3 with compact support, i.e. lap P = div V(g_N)
weakly (QUMOND's potential is -P). -/
theorem qumond_weak_solve {G a0 R : ℝ} (ha : 0 < a0) (hR : 0 < R) {rho : E3 → ℝ} (hr : Continuous rho)
    (hsupp : tsupport rho ⊆ closedBall 0 R) (hcom : ∫ y, rho y • y = 0) (hGM : 0 < G * ∫ y, rho y)
    {psi : E3 → ℝ} (hp : ContDiff ℝ 3 psi) (hc : HasCompactSupport psi) :
    ∫ x, (PhiW (Wr G a0 R rho) x - PhiS G (∫ y, rho y) R a0 x) * lap3 psi x
      = -∫ y, fderiv ℝ psi y (phantomV a0 (gN G rho y)) := by
  have hcr : HasCompactSupport rho := (isCompact_closedBall 0 R).of_isClosed_subset (isClosed_tsupport _) hsupp
  obtain ⟨C, hC, hdec⟩ := Wr_decay ha hR hr hsupp hcom hGM
  have hW := Wr_continuous (G := G) ha hR hr hcr
  obtain ⟨hphi, hphic⟩ := lap3_C1 hp hc
  set M := ∫ y, rho y
  have hInt := phiW_prod_integrable hW hC hdec hp hc
  have hA : Integrable (fun x => PhiW (Wr G a0 R rho) x * lap3 psi x) := by
    refine (hInt.integral_prod_left.const_mul (1 / (4 * Real.pi))).congr (Eventually.of_forall fun x => ?_)
    simp only [Function.uncurry_apply_pair, PhiW]
    rw [mul_assoc, ← integral_mul_const]
  have hB : Integrable (fun x => PhiS G M R a0 x * lap3 psi x) :=
    ((PhiS_contDiff ha hR hGM).continuous.mul hphi.continuous).integrable_of_hasCompactSupport hphic.mul_left
  have hfc : ∀ U : E3 → E3, Continuous U → Integrable (fun y => fderiv ℝ psi y (U y)) := by
    intro U hU
    refine Continuous.integrable_of_hasCompactSupport ((hp.continuous_fderiv (by norm_num)).clm_apply hU) ?_
    exact (hc.fderiv (𝕜 := ℝ)).mono' (fun y hy => subset_tsupport _ (fun h => hy (by simp [h])))
  have hVs : Continuous (fun y => phantomV a0 (gs G M R y)) := (phantomV_continuous ha).comp (gs_continuous hR)
  have e1 : (fun x => (PhiW (Wr G a0 R rho) x - PhiS G M R a0 x) * lap3 psi x)
      = fun x => PhiW (Wr G a0 R rho) x * lap3 psi x - PhiS G M R a0 x * lap3 psi x := by
    funext x; ring
  rw [e1, integral_sub hA hB, phiW_weak hW hC hdec hp hc, PhiS_weak ha hR hGM hp hc]
  have e2 : (fun y => fderiv ℝ psi y (phantomV a0 (gN G rho y)))
      = fun y => fderiv ℝ psi y (Wr G a0 R rho y) + fderiv ℝ psi y (phantomV a0 (gs G M R y)) := by
    funext y; rw [← map_add, Wr, sub_add_cancel]
  rw [e2, integral_add (hfc _ hW) (hfc _ hVs)]
  ring

end DRV1
