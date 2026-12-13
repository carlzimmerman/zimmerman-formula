import QW5C_Mid

/-!
# QW5_S2B_CLOSE — Poincare, gradient injectivity, and strict convexity

* `poincareTest` : the frozen 1-D Poincare inequality for the test class, exact constant `(b-a)^2`,
  assembled from the proved engine `abs_le_integral_deriv` and Cauchy-Schwarz in `L^2`;
* `poincare_H` : the same inequality on the completion, by density;
* `grad_injective` : `grad x = 0 -> x = 0`, the Poincare input to strict convexity (F4d of the
  BUILD lane names exactly this dependency);
* `phidens_pos` : a non-zero element of `H` has strictly positive exact-density integral;
* `strictConvexQ` : `StrictConvexQ`, from `MidpointGap` + `phi > 0` + `grad_injective`.
-/

noncomputable section

open MeasureTheory
open QW5.S2bBuild

namespace QW5.S2bClose

variable {a b : ℝ}

/-! ## The `L^2` norm of a representable element -/

theorem lp_norm_sq_toLp {μ : Measure ℝ} {f : ℝ → ℝ} (hf : MemLp f 2 μ) :
    ‖hf.toLp f‖ ^ 2 = ∫ x, f x ^ 2 ∂μ := by
  rw [lp_norm_sq]
  refine integral_congr_ae ?_
  filter_upwards [MemLp.coeFn_toLp hf] with x hx
  rw [hx, Real.norm_eq_abs, sq_abs]

/-! ## Cauchy-Schwarz in `L^2`, in the one form the 1-D Poincare step needs -/

theorem cauchy_schwarz_interval (u : SmoothCC a b) (hab : a < b) :
    (∫ t in Set.Ioo a b, |deriv u.1 t|) ^ 2 ≤
      (b - a) * ∫ t in Set.Ioo a b, |deriv u.1 t| ^ 2 := by
  have hvol : (μΩ a b).real Set.univ = b - a := by
    rw [Measure.real, Measure.restrict_apply_univ, Real.volume_Ioo,
      ENNReal.toReal_ofReal (by linarith)]
  have hF : MemLp (fun _ : ℝ => (1 : ℝ)) 2 (μΩ a b) := memLp_const 1
  have hG : MemLp (fun t => |deriv u.1 t|) 2 (μΩ a b) := u.memLp_deriv.abs
  set F : Lp ℝ 2 (μΩ a b) := hF.toLp (fun _ : ℝ => (1 : ℝ)) with hFdef
  set G : Lp ℝ 2 (μΩ a b) := hG.toLp (fun t => |deriv u.1 t|) with hGdef
  have hFcoe : (F : ℝ → ℝ) =ᵐ[μΩ a b] fun _ => (1 : ℝ) := by
    rw [hFdef]; exact MemLp.coeFn_toLp hF
  have hGcoe : (G : ℝ → ℝ) =ᵐ[μΩ a b] fun t => |deriv u.1 t| := by
    rw [hGdef]; exact MemLp.coeFn_toLp hG
  have hinner : inner ℝ F G = ∫ t in Set.Ioo a b, |deriv u.1 t| := by
    rw [L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [hFcoe, hGcoe] with t h1 h2
    rw [Real.inner_apply, h1, h2, one_mul]
  have hnormF : ‖F‖ ^ 2 = b - a := by
    have hcongr : ∀ᵐ t ∂(μΩ a b), ‖F t‖ ^ 2 = (1 : ℝ) := by
      filter_upwards [hFcoe] with t h1
      rw [h1]
      simp
    calc ‖F‖ ^ 2 = ∫ t, ‖F t‖ ^ 2 ∂(μΩ a b) := lp_norm_sq F
      _ = ∫ t, (1 : ℝ) ∂(μΩ a b) := integral_congr_ae hcongr
      _ = b - a := by rw [integral_const, hvol, smul_eq_mul, mul_one]
  have hnormG : ‖G‖ ^ 2 = ∫ t in Set.Ioo a b, |deriv u.1 t| ^ 2 := by
    have hcongr : ∀ᵐ t ∂(μΩ a b), ‖G t‖ ^ 2 = |deriv u.1 t| ^ 2 := by
      filter_upwards [hGcoe] with t h1
      rw [h1, Real.norm_eq_abs, sq_abs]
    calc ‖G‖ ^ 2 = ∫ t, ‖G t‖ ^ 2 ∂(μΩ a b) := lp_norm_sq G
      _ = ∫ t, |deriv u.1 t| ^ 2 ∂(μΩ a b) := integral_congr_ae hcongr
  have hCS := abs_real_inner_le_norm F G
  have hsq : (inner ℝ F G) ^ 2 ≤ (‖F‖ * ‖G‖) ^ 2 := by
    rw [← sq_abs (inner ℝ F G)]
    exact pow_le_pow_left₀ (abs_nonneg _) hCS 2
  have hmul : (‖F‖ * ‖G‖) ^ 2 = ‖F‖ ^ 2 * ‖G‖ ^ 2 := by ring
  have hI0 : 0 ≤ ∫ t in Set.Ioo a b, |deriv u.1 t| := integral_nonneg fun t => abs_nonneg _
  nlinarith [hsq, hmul, hinner, hnormF, hnormG, hI0]

/-! ## F5 at test level: `PoincareTest`, verbatim -/

theorem poincareTest (a b : ℝ) : PoincareTest a b := by
  intro u
  by_cases hab : a < b
  · have hvol : (μΩ a b).real Set.univ = b - a := by
      rw [Measure.real, Measure.restrict_apply_univ, Real.volume_Ioo,
        ENNReal.toReal_ofReal (by linarith)]
    set I : ℝ := ∫ t in Set.Ioo a b, |deriv u.1 t| with hI
    have hI0 : 0 ≤ I := integral_nonneg fun t => abs_nonneg _
    have hpt : ∀ᵐ x ∂(μΩ a b), u.1 x ^ 2 ≤ I ^ 2 := by
      filter_upwards [ae_restrict_mem measurableSet_Ioo] with x hx
      have h := abs_le_integral_deriv u hx
      rw [show u.1 x ^ 2 = |u.1 x| ^ 2 by rw [sq_abs]]
      exact pow_le_pow_left₀ (abs_nonneg _) h 2
    have hu2 : Integrable (fun x => u.1 x ^ 2) (μΩ a b) := by
      simpa only [Real.norm_eq_abs, sq_abs] using u.memLp.integrable_norm_pow two_ne_zero
    have hstep2 : ∫ x, u.1 x ^ 2 ∂(μΩ a b) ≤ ∫ x, I ^ 2 ∂(μΩ a b) :=
      integral_mono_ae hu2 (integrable_const _) hpt
    have hconst : ∫ x, I ^ 2 ∂(μΩ a b) = I ^ 2 * (b - a) := by
      rw [integral_const, hvol, smul_eq_mul]
      ring
    have hCS : I ^ 2 ≤ (b - a) * ∫ t, |deriv u.1 t| ^ 2 ∂(μΩ a b) := cauchy_schwarz_interval u hab
    have hsq : ∫ t, |deriv u.1 t| ^ 2 ∂(μΩ a b) = ∫ t, deriv u.1 t ^ 2 ∂(μΩ a b) :=
      integral_congr_ae (Filter.Eventually.of_forall fun t => by simp only [sq_abs])
    have hba : 0 ≤ b - a := by linarith
    have hstep3 : I ^ 2 * (b - a) ≤
        (b - a) ^ 2 * ∫ t, deriv u.1 t ^ 2 ∂(μΩ a b) := by
      calc I ^ 2 * (b - a) ≤ ((b - a) * ∫ t, |deriv u.1 t| ^ 2 ∂(μΩ a b)) * (b - a) :=
            mul_le_mul_of_nonneg_right hCS hba
        _ = (b - a) ^ 2 * ∫ t, deriv u.1 t ^ 2 ∂(μΩ a b) := by rw [hsq]; ring
    linarith [hstep2, hconst]
  · have hempty : Set.Ioo a b = ∅ := Set.Ioo_eq_empty hab
    have hzero : μΩ a b = 0 := by rw [μΩ, hempty, Measure.restrict_empty]
    rw [hzero]
    simp

/-! ## F5 on the completion, and gradient injectivity -/

theorem poincare_H (x : H a b) :
    ‖incl a b x‖ ^ 2 ≤ (b - a) ^ 2 * ‖grad a b x‖ ^ 2 := by
  have hclosed : IsClosed {x : H a b | ‖incl a b x‖ ^ 2 ≤ (b - a) ^ 2 * ‖grad a b x‖ ^ 2} :=
    isClosed_le (by continuity) (by continuity)
  refine UniformSpace.Completion.induction_on x hclosed ?_
  intro v
  have hv : (v : Ambient a b) ∈ ccSubmodule a b := by
    rw [← graphSpace_eq]
    exact v.2
  obtain ⟨u, hu⟩ := hv
  have hvsub : v = (⟨graphFun u, graphFun_mem u⟩ : GraphSpace a b) := Subtype.ext hu.symm
  subst hvsub
  rw [incl_graphFun, grad_graphFun, lp_norm_sq_toLp u.memLp, lp_norm_sq_toLp u.memLp_deriv]
  linarith [poincareTest a b u]

/-- The unsquared form of `poincare_H` for `a <= b`: `||incl x|| <= (b - a) ||grad x||`. -/
theorem poincare_H_le (hab : a ≤ b) (x : H a b) :
    ‖incl a b x‖ ≤ (b - a) * ‖grad a b x‖ := by
  have h := poincare_H x
  have h1 : ‖incl a b x‖ = Real.sqrt (‖incl a b x‖ ^ 2) :=
    (Real.sqrt_sq (norm_nonneg _)).symm
  rw [h1]
  calc Real.sqrt (‖incl a b x‖ ^ 2)
      ≤ Real.sqrt ((b - a) ^ 2 * ‖grad a b x‖ ^ 2) := Real.sqrt_le_sqrt h
    _ = (b - a) * ‖grad a b x‖ := by
        rw [Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by linarith),
          Real.sqrt_sq (norm_nonneg _)]

/-- **Gradient injectivity**: Poincare on `H` makes `grad` injective. -/
theorem grad_injective (x : H a b) (h : grad a b x = 0) : x = 0 := by
  have h1 : ‖x‖ ^ 2 = ‖incl a b x‖ ^ 2 + ‖grad a b x‖ ^ 2 := norm_sq_decomp x
  have h2 : ‖incl a b x‖ ^ 2 ≤ (b - a) ^ 2 * ‖grad a b x‖ ^ 2 := poincare_H x
  rw [h] at h1 h2
  simp only [norm_zero, pow_two, mul_zero, add_zero] at h1 h2
  have hz : ‖x‖ = 0 := by
    have := abs_nonneg (‖x‖)
    nlinarith [norm_nonneg x, norm_nonneg (incl a b x)]
  exact norm_eq_zero.mp hz

/-! ## Strict positivity of the exact-density integral off zero -/

theorem support_phi_eq (K : SOB1.Coef) (x : H a b) :
    Function.support (fun t => phi K.a0 (|grad a b x t| / 4)) =
      Function.support (fun t => grad a b x t) := by
  ext t
  simp only [Function.mem_support]
  constructor
  · intro h hg
    exact h (by rw [hg]; simp [phi])
  · intro h hp
    have hz := (phi_eq_zero_iff K.a0_pos (by positivity : (0 : ℝ) ≤ |grad a b x t| / 4)).1 hp
    have hz' : |grad a b x t| = 0 := by
      have := abs_nonneg (grad a b x t)
      linarith
    exact h (abs_eq_zero.mp hz')

theorem support_norm_sq (x : H a b) :
    Function.support (fun t => ‖grad a b x t‖ ^ 2) =
      Function.support (fun t => grad a b x t) := by
  ext t
  simp only [Function.mem_support, ne_eq,
    pow_eq_zero_iff (by norm_num : (2 : ℕ) ≠ 0), norm_eq_zero]

/-- **A non-zero element of `H` has strictly positive exact-density integral.** -/
theorem phidens_pos (K : SOB1.Coef) (x : H a b) (hx : x ≠ 0) : 0 < phidens K x := by
  have hg : grad a b x ≠ 0 := fun h => hx (grad_injective x h)
  have hint : Integrable (fun t => phi K.a0 (|grad a b x t| / 4)) (μΩ a b) :=
    integrable_phi_grad K x
  have hnn : 0 ≤ᵐ[μΩ a b] fun t => phi K.a0 (|grad a b x t| / 4) :=
    Filter.Eventually.of_forall fun t => phi_nonneg K.a0_pos (by positivity)
  have hInt : Integrable (fun t => ‖grad a b x t‖ ^ 2) (μΩ a b) :=
    (Lp.memLp (grad a b x)).integrable_norm_pow two_ne_zero
  have hnn2 : 0 ≤ᵐ[μΩ a b] fun t => ‖grad a b x t‖ ^ 2 :=
    Filter.Eventually.of_forall fun t => by positivity
  have hpos2 : 0 < ∫ t, ‖grad a b x t‖ ^ 2 ∂(μΩ a b) := by
    rw [← lp_norm_sq (grad a b x)]
    exact pow_pos (norm_pos_iff.mpr hg) 2
  have hsupp : 0 < μΩ a b (Function.support fun t => ‖grad a b x t‖ ^ 2) :=
    (integral_pos_iff_support_of_nonneg_ae hnn2 hInt).1 hpos2
  rw [support_norm_sq] at hsupp
  rw [phidens]
  refine (integral_pos_iff_support_of_nonneg_ae hnn hint).2 ?_
  rwa [support_phi_eq]

/-! ## F4d: `StrictConvexQ`, verbatim -/

/-- **F4d, closed**: strict convexity of the energy on the completion. -/
theorem strictConvexQ (K : SOB1.Coef) (a b : ℝ) : StrictConvexQ K a b := by
  intro x y hne
  have hgap := midpointGap K a b x y
  have hxy : x - y ≠ 0 := sub_ne_zero.mpr hne
  have hc : (0 : ℝ) < K.c / K.a0 ^ 2 := div_pos K.c_pos (pow_pos K.a0_pos 2)
  have hpos : 0 < (K.c / K.a0 ^ 2) * phidens K (x - y) :=
    mul_pos hc (phidens_pos K (x - y) hxy)
  linarith

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
