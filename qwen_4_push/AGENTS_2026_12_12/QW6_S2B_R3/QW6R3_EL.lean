import QWMD_Min
import QWMD_WLSC
import SOB1.Pointwise
import Mathlib.Analysis.Calculus.ParametricIntegral

/-!
# QW6_S2B_R3 — E1: the Euler–Lagrange link for the bounded-domain minimiser

Lane QW6_S2B_R3, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. This module proves the theorem DRV1 A23 found missing: the unique minimiser `u` of
`Jfun K ell = Qfun K - ell` on the QW5_S2B_MULTID completion `H Omega` satisfies the weak equation
against every `v : H Omega` and, in particular, against every test function.

The engine is the Gateaux derivative of `Qfun` along a line: `K.Pf_line` is the pointwise
derivative, and Mathlib's derivative-under-the-integral theorem
(`hasDerivAt_integral_of_dominated_loc_of_deriv_le`) upgrades it to the integral. At a minimiser
the derivative of `t |-> Jfun K ell (u + t • v)` at `0` is `subgradFun K u v - ell v`, and it must
vanish because `0` is a minimum.

Nothing here uses dimension 1; every statement is for the general finite-dimensional real inner
product space of QW5_S2bMulti.
-/

noncomputable section

open MeasureTheory Filter Topology
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW6.S2bR3

open QW5.S2bMulti

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E}

/-- The test class `C_c^inf(Omega)` as an element of the completion `H Omega`. -/
def ofTest (u : SmoothCC Ω) : H Ω :=
  ((⟨graphFun u, graphFun_mem u⟩ : GraphSpace Ω) : H Ω)

theorem grad_ofTest (u : SmoothCC Ω) :
    grad Ω (ofTest u) = u.memLp_grd.toLp (grd u.1) :=
  grad_graphFun u

theorem incl_ofTest (u : SmoothCC Ω) :
    incl Ω (ofTest u) = u.memLp.toLp u.1 :=
  incl_graphFun u

theorem ofTest_zero : ofTest (ccZero (Ω := Ω)) = 0 := by
  have h : (⟨graphFun (ccZero (Ω := Ω)), graphFun_mem _⟩ : GraphSpace Ω) = 0 := by
    apply Subtype.ext
    exact graphFun_zero
  simp [ofTest, h]

/-- The subgradient functional evaluated at a test function is the `L^2` pairing of the flux
against the test gradient. -/
theorem subgradFun_ofTest (K : SOB1.Coef) (y : H Ω) (u : SmoothCC Ω) :
    subgradFun K y (ofTest u) =
      ∫ x, ⟪K.Df (grad Ω y x), grd u.1 x⟫_ℝ ∂(μΩ Ω) := by
  rw [subgradFun_apply, grad_ofTest]
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [DfLp_coeFn K y, MemLp.coeFn_toLp u.memLp_grd] with x hx hy
  rw [hx, hy]

/-- The subgradient at `y` against itself: `subgradFun K y y = ∫ ⟪Df (grad y), grad y⟫`. -/
theorem subgradFun_self (K : SOB1.Coef) (y : H Ω) :
    subgradFun K y y = ∫ x, ⟪K.Df (grad Ω y x), grad Ω y x⟫_ℝ ∂(μΩ Ω) := by
  rw [subgradFun_apply]
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [DfLp_coeFn K y] with x hx
  rw [hx]

/-! ## The Gateaux derivative of the energy along a line -/

/-- Pointwise derivative bound of the energy along a line. -/
theorem pf_line_bound (K : SOB1.Coef) (a b : E) :
    ‖⟪K.Df a, b⟫_ℝ‖ ≤ (2 * K.c / K.a0 ^ 2) * ‖a‖ * ‖b‖ := by
  have h := K.Df_bound a
  calc ‖⟪K.Df a, b⟫_ℝ‖ = |⟪K.Df a, b⟫_ℝ| := (Real.norm_eq_abs _)
    _ ≤ ‖K.Df a‖ * ‖b‖ := abs_real_inner_le_norm _ _
    _ ≤ (2 * K.c / K.a0 ^ 2 * ‖a‖) * ‖b‖ :=
        mul_le_mul_of_nonneg_right h (norm_nonneg _)
    _ = (2 * K.c / K.a0 ^ 2) * ‖a‖ * ‖b‖ := by ring

/-- **The Gateaux derivative of `Qfun` along a line.** For every `y v : H Omega`,
`t |-> Qfun K (y + t • v)` has derivative `subgradFun K y v` at `0`. -/
theorem gateaux_hasDerivAt (K : SOB1.Coef) (y v : H Ω) :
    HasDerivAt (fun t : ℝ => Qfun K (y + t • v)) (subgradFun K y v) 0 := by
  set b : E → E := fun x => grad Ω v x with hb
  set a : E → E := fun x => grad Ω y x with ha
  have hbL : MemLp b 2 (μΩ Ω) := Lp.memLp (grad Ω v)
  have haL : MemLp a 2 (μΩ Ω) := Lp.memLp (grad Ω y)
  have hb2 : Integrable (fun x => ‖b x‖ ^ 2) (μΩ Ω) := hbL.integrable_norm_pow two_ne_zero
  have hab : Integrable (fun x => ‖a x‖ * ‖b x‖) (μΩ Ω) := haL.norm.integrable_mul hbL.norm
  set C : ℝ := 2 * K.c / K.a0 ^ 2 with hC
  have hC0 : 0 ≤ C := by
    have h1 := K.c_pos; have h2 := K.a0_pos; rw [hC]; positivity
  set bound : E → ℝ := fun x => C * (‖a x‖ + ‖b x‖) * ‖b x‖ with hbound
  have hbound_int : Integrable bound (μΩ Ω) := by
    have h1 : Integrable (fun x => C * (‖a x‖ * ‖b x‖ + ‖b x‖ ^ 2)) (μΩ Ω) :=
      ((hab.add hb2).const_mul C)
    refine h1.congr (Filter.Eventually.of_forall fun x => ?_)
    simp only [hbound]; ring
  have hF_meas : ∀ᶠ t : ℝ in 𝓝 (0 : ℝ),
      AEStronglyMeasurable (fun x => K.Pf (a x + t • b x)) (μΩ Ω) := by
    filter_upwards with t
    have hsum : AEStronglyMeasurable (fun x => a x + t • b x) (μΩ Ω) :=
      haL.aestronglyMeasurable.add
        ((t • ContinuousLinearMap.id ℝ E).continuous.comp_aestronglyMeasurable
          hbL.aestronglyMeasurable)
    exact K.Pf_continuous.comp_aestronglyMeasurable hsum
  have hF_int : Integrable (fun x => K.Pf (a x + (0 : ℝ) • b x)) (μΩ Ω) := by
    simpa only [zero_smul, add_zero, ha] using integrable_Pf_grad (K := K) (Ω := Ω) y
  have hF'_meas : AEStronglyMeasurable (fun x => ⟪K.Df (a x + (0 : ℝ) • b x), b x⟫_ℝ)
      (μΩ Ω) := by
    have h1 : AEStronglyMeasurable (fun x => K.Df (a x)) (μΩ Ω) :=
      K.Df_continuous.comp_aestronglyMeasurable haL.aestronglyMeasurable
    have h2 : AEStronglyMeasurable (fun x => b x) (μΩ Ω) := hbL.aestronglyMeasurable
    simpa only [zero_smul, add_zero, ha] using h1.inner h2
  have h_bound : ∀ᵐ x ∂(μΩ Ω), ∀ t ∈ (Set.Ioo (-1 : ℝ) 1),
      ‖⟪K.Df (a x + t • b x), b x⟫_ℝ‖ ≤ bound x := by
    filter_upwards with x t ht
    have ht1 : |t| < 1 := by
      rw [abs_lt]; exact ⟨ht.1, ht.2⟩
    have h := pf_line_bound K (a x + t • b x) (b x)
    have hnb : ‖a x + t • b x‖ ≤ ‖a x‖ + ‖b x‖ := by
      refine (norm_add_le _ _).trans ?_
      rw [norm_smul, Real.norm_eq_abs]
      have hmul : |t| * ‖b x‖ ≤ 1 * ‖b x‖ :=
        mul_le_mul_of_nonneg_right ht1.le (norm_nonneg _)
      linarith
    calc ‖⟪K.Df (a x + t • b x), b x⟫_ℝ‖ ≤ C * ‖a x + t • b x‖ * ‖b x‖ := by
          simpa only [hC] using h
      _ ≤ C * (‖a x‖ + ‖b x‖) * ‖b x‖ := by
          have hb0 : 0 ≤ ‖b x‖ := norm_nonneg _
          have h1 : C * ‖a x + t • b x‖ ≤ C * (‖a x‖ + ‖b x‖) :=
            mul_le_mul_of_nonneg_left hnb hC0
          nlinarith
      _ = bound x := rfl
  have h_diff : ∀ᵐ x ∂(μΩ Ω), ∀ t ∈ (Set.Ioo (-1 : ℝ) 1),
      HasDerivAt (fun s : ℝ => K.Pf (a x + s • b x)) ⟪K.Df (a x + t • b x), b x⟫_ℝ t := by
    filter_upwards with x t ht
    simpa only using K.Pf_line (a x) (b x) t
  obtain ⟨-, hder⟩ := hasDerivAt_integral_of_dominated_loc_of_deriv_le
    (μ := μΩ Ω) (F := fun t x => K.Pf (a x + t • b x))
    (F' := fun t x => ⟪K.Df (a x + t • b x), b x⟫_ℝ)
    (s := Set.Ioo (-1 : ℝ) 1) (x₀ := 0) (bound := bound)
    (IsOpen.mem_nhds isOpen_Ioo (by constructor <;> norm_num : (0 : ℝ) ∈ Set.Ioo (-1 : ℝ) 1))
    hF_meas hF_int hF'_meas h_bound hbound_int h_diff
  have hfun : (fun t : ℝ => Qfun K (y + t • v)) =
      fun t => ∫ x, K.Pf (a x + t • b x) ∂(μΩ Ω) := by
    funext t
    unfold Qfun
    refine integral_congr_ae ?_
    have h1 : grad Ω (y + t • v) = grad Ω y + t • grad Ω v := by
      rw [map_add, map_smul]
    filter_upwards [Lp.coeFn_add (grad Ω y) (t • grad Ω v), Lp.coeFn_smul t (grad Ω v)]
      with x h2 h3
    rw [h1, h2, Pi.add_apply, h3]
    simp only [Pi.smul_apply, ha, hb]
  have hint : (∫ x, ⟪K.Df (a x + (0 : ℝ) • b x), b x⟫_ℝ ∂(μΩ Ω)) = subgradFun K y v := by
    simp only [zero_smul, add_zero, ha, hb]
    rw [subgradFun_apply, L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [DfLp_coeFn K y] with x hx
    rw [hx]
  rw [hfun]
  rw [hint] at hder
  exact hder

/-! ## E1: the weak equation at the minimiser -/

/-- **The Euler–Lagrange link, `H`-level.** A minimiser of `Jfun K ell` satisfies the weak
equation against every element of the completion. -/
theorem el_of_min (K : SOB1.Coef) (ell : H Ω →L[ℝ] ℝ) {u : H Ω}
    (hmin : ∀ y : H Ω, Jfun K ell u ≤ Jfun K ell y) :
    ∀ v : H Ω, subgradFun K u v = ell v := by
  intro v
  have hder := gateaux_hasDerivAt K u v
  -- the affine part, evaluated at `u`: `ell (u + t • v) = ell u + t * ell v`
  have hell : ∀ t : ℝ, ell (u + t • v) = ell u + t * ell v := by
    intro t
    rw [map_add, map_smul, smul_eq_mul]
  have h1 : HasDerivAt (fun t : ℝ => Qfun K (u + t • v) - ell u) (subgradFun K u v) 0 :=
    hder.sub_const (ell u)
  have h2 : HasDerivAt (fun t : ℝ => t * ell v) (ell v) 0 := by
    have h := (hasDerivAt_id (0 : ℝ)).const_mul (ell v)
    simpa [mul_comm] using h
  have h3 : HasDerivAt (fun t : ℝ => (Qfun K (u + t • v) - ell u) - t * ell v)
      (subgradFun K u v - ell v) 0 := h1.sub h2
  have hJ : HasDerivAt (fun t : ℝ => Jfun K ell (u + t • v)) (subgradFun K u v - ell v) 0 := by
    convert h3 using 1
    ext t
    simp only [Jfun, hell t]
    ring
  have hmin' : IsLocalMin (fun t : ℝ => Jfun K ell (u + t • v)) 0 := by
    refine Filter.Eventually.of_forall fun t => ?_
    have h := hmin (u + t • v)
    have h0 : u + (0 : ℝ) • v = u := by rw [zero_smul ℝ v, add_zero]
    change Jfun K ell (u + (0 : ℝ) • v) ≤ Jfun K ell (u + t • v)
    rw [h0]
    exact h
  have hzero := hmin'.hasDerivAt_eq_zero hJ
  exact sub_eq_zero.1 hzero

/-- **The Euler–Lagrange link, test-function form.** The weak equation against every
`φ : SmoothCC Omega`. -/
theorem el_of_min_test (K : SOB1.Coef) (ell : H Ω →L[ℝ] ℝ) {u : H Ω}
    (hmin : ∀ y : H Ω, Jfun K ell u ≤ Jfun K ell y) (φ : SmoothCC Ω) :
    ∫ x, ⟪K.Df (grad Ω u x), grd φ.1 x⟫_ℝ ∂(μΩ Ω) = ell (ofTest φ) := by
  rw [← subgradFun_ofTest K u φ]
  exact el_of_min K ell hmin (ofTest φ)

/-- **The Euler–Lagrange link from `ExistsUniqueMin`.** -/
theorem el_of_existsUniqueMin (K : SOB1.Coef) (ell : H Ω →L[ℝ] ℝ) (_h : ExistsUniqueMin K Ω ell)
    {u : H Ω} (hu : ∀ y : H Ω, Jfun K ell u ≤ Jfun K ell y) :
    ∀ v : H Ω, subgradFun K u v = ell v :=
  el_of_min K ell hu

/-- **The energy identity at the minimiser**: testing the weak equation with `u` itself. -/
theorem el_energy (K : SOB1.Coef) (ell : H Ω →L[ℝ] ℝ) {u : H Ω}
    (hmin : ∀ y : H Ω, Jfun K ell u ≤ Jfun K ell y) :
    ∫ x, ⟪K.Df (grad Ω u x), grad Ω u x⟫_ℝ ∂(μΩ Ω) = ell u := by
  rw [← subgradFun_self K u]
  exact el_of_min K ell hmin u

/-! ## The source functional -/

/-- The scalar source functional `v |-> ∫ rho * (incl v)`, for `rho in L^2`. -/
def srcFun (rho : Lp ℝ 2 (μΩ Ω)) : H Ω →L[ℝ] ℝ :=
  (innerSL ℝ rho).comp (incl Ω)

theorem srcFun_apply (rho : Lp ℝ 2 (μΩ Ω)) (v : H Ω) :
    srcFun rho v = ∫ x, rho x * incl Ω v x ∂(μΩ Ω) := by
  rw [srcFun]
  simp only [ContinuousLinearMap.comp_apply, innerSL_apply_apply, L2.inner_def]
  refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
  change inner ℝ (rho x) (incl Ω v x) = rho x * incl Ω v x
  rw [Real.inner_apply]

theorem srcFun_ofTest (rho : Lp ℝ 2 (μΩ Ω)) (φ : SmoothCC Ω) :
    srcFun rho (ofTest φ) = ∫ x, rho x * φ.1 x ∂(μΩ Ω) := by
  rw [srcFun_apply, incl_ofTest]
  refine integral_congr_ae ?_
  filter_upwards [MemLp.coeFn_toLp φ.memLp] with x hx
  rw [hx]

/-- **The distributional form**: if `u` minimises `Qfun K + srcFun rho` (i.e. `ell = -srcFun rho`),
the minimiser's flux has weak divergence `rho`. -/
theorem el_source (K : SOB1.Coef) (rho : Lp ℝ 2 (μΩ Ω)) {u : H Ω}
    (hmin : ∀ y : H Ω, Jfun K (-(srcFun rho)) u ≤ Jfun K (-(srcFun rho)) y)
    (φ : SmoothCC Ω) :
    ∫ x, ⟪K.Df (grad Ω u x), grd φ.1 x⟫_ℝ ∂(μΩ Ω) = -∫ x, rho x * φ.1 x ∂(μΩ Ω) := by
  have h := el_of_min_test K (-(srcFun rho)) hmin φ
  rw [ContinuousLinearMap.neg_apply, srcFun_ofTest] at h
  exact h

theorem el_source_self (K : SOB1.Coef) (rho : Lp ℝ 2 (μΩ Ω)) {u : H Ω}
    (hmin : ∀ y : H Ω, Jfun K (-(srcFun rho)) u ≤ Jfun K (-(srcFun rho)) y) :
    ∫ x, ⟪K.Df (grad Ω u x), grad Ω u x⟫_ℝ ∂(μΩ Ω)
      = -∫ x, rho x * incl Ω u x ∂(μΩ Ω) := by
  have h := el_energy K (-(srcFun rho)) hmin
  rw [h, ContinuousLinearMap.neg_apply, srcFun_apply]

/-- The record's `Df` is `(2c/a0^2) mu(|.|/a0) (.)`; at `c = a0^2/(8 pi G)` the factor is
`1/(4 pi G)`. -/
theorem two_c_div_a0_sq (K : SOB1.Coef) {G : ℝ} (hG : K.c = K.a0 ^ 2 / (8 * Real.pi * G)) :
    2 * K.c / K.a0 ^ 2 = 1 / (4 * Real.pi * G) := by
  rw [hG]
  have h1 := K.a0_pos
  have hp := Real.pi_ne_zero
  field_simp
  ring

/-- **The physical weak equation**: with `K.c = a0^2/(8 pi G)`,
`∫ ⟪mu(|grad u|/a0) • grad u, grad φ⟫ = -4 pi G ∫ rho φ`, i.e.
`div (mu(|grad u|/a0) grad u) = 4 pi G rho` weakly. -/
theorem el_physical (K : SOB1.Coef) {G : ℝ} (hG : K.c = K.a0 ^ 2 / (8 * Real.pi * G))
    (rho : Lp ℝ 2 (μΩ Ω)) {u : H Ω}
    (hmin : ∀ y : H Ω, Jfun K (-(srcFun rho)) u ≤ Jfun K (-(srcFun rho)) y)
    (φ : SmoothCC Ω) :
    ∫ x, ⟪DRV1.muB (‖grad Ω u x‖ / K.a0) • grad Ω u x, grd φ.1 x⟫_ℝ ∂(μΩ Ω)
      = -4 * Real.pi * G * ∫ x, rho x * φ.1 x ∂(μΩ Ω) := by
  have h := el_source K rho hmin φ
  have hcoef := two_c_div_a0_sq K hG
  have hGne : 4 * Real.pi * G ≠ 0 := by
    intro hh
    have h8 : 8 * Real.pi * G = 0 := by linarith
    have hc0 : K.c = 0 := by rw [hG, h8]; simp
    exact (ne_of_gt K.c_pos) hc0
  have hDf : ∀ x, K.Df (grad Ω u x)
      = (2 * K.c / K.a0 ^ 2) • (DRV1.muB (‖grad Ω u x‖ / K.a0) • grad Ω u x) := by
    intro x
    unfold SOB1.Coef.Df
    rw [K.norm_scale, smul_smul]
  have hmain : ∫ x, ⟪DRV1.muB (‖grad Ω u x‖ / K.a0) • grad Ω u x, grd φ.1 x⟫_ℝ ∂(μΩ Ω)
      = (4 * Real.pi * G) * ∫ x, ⟪K.Df (grad Ω u x), grd φ.1 x⟫_ℝ ∂(μΩ Ω) := by
    rw [← integral_const_mul]
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    have hG0 : G ≠ 0 := fun hh => hGne (by simp [hh])
    simp only [hDf, hcoef, real_inner_smul_left]
    field_simp
  rw [hmain, h]
  ring

end QW6.S2bR3

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
