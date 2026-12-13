import QWMD_Mid

/-!
# QW5_S2B_MULTID — Poincare on the completion, gradient injectivity, strict convexity

This module carries the *transfer* step, which is dimension-agnostic:

* `poincare_H` : `PoincareTest C Omega -> ||incl x||^2 <= C * ||grad x||^2` for every `x : H Omega`,
  by density and continuity (exactly the 1-D `poincare_H` argument, with the vector gradient);
* `grad_injective_of_poincare` : `grad x = 0 -> x = 0`;
* `phidens_pos_of_gradInj` : a non-zero element of `H` has strictly positive exact-density
  integral;
* `strictConvexQ_of_gradInj` : `StrictConvexQ`, from `MidpointGap` + `phi > 0` + `grad` injective.

The analytic content (`PoincareTest`) is *not* proved here: it is proved for the interval at
`E = R` in `QWMD_Poincare1` (d = 1) and, for `finrank R E >= 2`, in `QWMD_PoincareD`.
-/

noncomputable section

open MeasureTheory
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

open QW5.S2bBuild (phi phi_nonneg phi_le_sq phi_eq_zero_iff)

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E} {C : ℝ}

/-- The `L^2` norm of a representable real-valued element, as an integral of squares. -/
theorem lp_norm_sq_real {μ : Measure E} {f : E → ℝ} (hf : MemLp f 2 μ) :
    ‖hf.toLp f‖ ^ 2 = ∫ x, f x ^ 2 ∂μ := by
  rw [lp_norm_sq]
  exact integral_congr_ae (by
    filter_upwards [MemLp.coeFn_toLp hf] with x hx
    rw [hx, Real.norm_eq_abs, sq_abs])

/-- **Poincare on the completion**, from the test-level statement. -/
theorem poincare_H (hC : PoincareTest C Ω) (hC0 : 0 ≤ C) (x : H Ω) :
    ‖incl Ω x‖ ^ 2 ≤ C * ‖grad Ω x‖ ^ 2 := by
  have hclosed : IsClosed {x : H Ω | ‖incl Ω x‖ ^ 2 ≤ C * ‖grad Ω x‖ ^ 2} :=
    isClosed_le (by continuity) (by continuity)
  refine UniformSpace.Completion.induction_on x hclosed ?_
  intro v
  have hv : (v : Ambient Ω) ∈ ccSubmodule Ω := by
    rw [← graphSpace_eq]
    exact v.2
  obtain ⟨u, hu⟩ := hv
  have hvsub : v = (⟨graphFun u, graphFun_mem u⟩ : GraphSpace Ω) := Subtype.ext hu.symm
  subst hvsub
  rw [incl_graphFun, grad_graphFun, lp_norm_sq_real u.memLp,
    lp_norm_sq (u.memLp_grd.toLp (grd u.1))]
  rw [show (∫ x, ‖(u.memLp_grd.toLp (grd u.1) : E → E) x‖ ^ 2 ∂(μΩ Ω)) =
      ∫ x, ‖grd u.1 x‖ ^ 2 ∂(μΩ Ω) from by
    refine integral_congr_ae ?_
    filter_upwards [MemLp.coeFn_toLp u.memLp_grd] with x hx
    rw [hx]]
  exact hC u

/-- **Gradient injectivity** on the completion, from Poincare. -/
theorem grad_injective_of_poincare (hC : PoincareTest C Ω) (hC0 : 0 ≤ C) (x : H Ω)
    (h : grad Ω x = 0) : x = 0 := by
  have h1 : ‖x‖ ^ 2 = ‖incl Ω x‖ ^ 2 + ‖grad Ω x‖ ^ 2 := norm_sq_decomp x
  have h2 : ‖incl Ω x‖ ^ 2 ≤ C * ‖grad Ω x‖ ^ 2 := poincare_H hC hC0 x
  rw [h] at h1 h2
  simp only [norm_zero, pow_two, mul_zero, add_zero] at h1 h2
  have hz : ‖x‖ = 0 := by
    have := abs_nonneg (‖x‖)
    nlinarith [norm_nonneg x, norm_nonneg (incl Ω x)]
  exact norm_eq_zero.mp hz

/-- `PoincareTest` implies `GradInj`. -/
theorem gradInj_of_poincare (hC : PoincareTest C Ω) (hC0 : 0 ≤ C) : GradInj Ω :=
  fun x h => grad_injective_of_poincare hC hC0 x h

/-! ## Strict positivity of the exact-density integral off zero -/

theorem support_phi_eq (K : SOB1.Coef) (x : H Ω) :
    Function.support (fun t => phi K.a0 (‖grad Ω x t‖ / 4)) =
      Function.support (fun t => grad Ω x t) := by
  ext t
  simp only [Function.mem_support]
  constructor
  · intro h hg
    exact h (by rw [hg]; simp [phi])
  · intro h hp
    have hz := (phi_eq_zero_iff K.a0_pos (by positivity : (0 : ℝ) ≤ ‖grad Ω x t‖ / 4)).1 hp
    have hz' : ‖grad Ω x t‖ = 0 := by
      have := norm_nonneg (grad Ω x t)
      linarith
    exact h (norm_eq_zero.mp hz')

theorem support_norm_sq (x : H Ω) :
    Function.support (fun t => ‖grad Ω x t‖ ^ 2) =
      Function.support (fun t => grad Ω x t) := by
  ext t
  simp only [Function.mem_support, ne_eq,
    pow_eq_zero_iff (by norm_num : (2 : ℕ) ≠ 0), norm_eq_zero]

/-- **A non-zero element of `H` has strictly positive exact-density integral.** -/
theorem phidens_pos_of_gradInj (K : SOB1.Coef) (hInj : GradInj Ω) (x : H Ω) (hx : x ≠ 0) :
    0 < phidens K x := by
  have hg : grad Ω x ≠ 0 := fun h => hx (hInj x h)
  have hint : Integrable (fun t => phi K.a0 (‖grad Ω x t‖ / 4)) (μΩ Ω) :=
    integrable_phi_grad K x
  have hnn : 0 ≤ᵐ[μΩ Ω] fun t => phi K.a0 (‖grad Ω x t‖ / 4) :=
    Filter.Eventually.of_forall fun t => phi_nonneg K.a0_pos (by positivity)
  have hInt : Integrable (fun t => ‖grad Ω x t‖ ^ 2) (μΩ Ω) :=
    (Lp.memLp (grad Ω x)).integrable_norm_pow two_ne_zero
  have hnn2 : 0 ≤ᵐ[μΩ Ω] fun t => ‖grad Ω x t‖ ^ 2 :=
    Filter.Eventually.of_forall fun t => by positivity
  have hpos2 : 0 < ∫ t, ‖grad Ω x t‖ ^ 2 ∂(μΩ Ω) := by
    rw [← lp_norm_sq (grad Ω x)]
    exact pow_pos (norm_pos_iff.mpr hg) 2
  have hsupp : 0 < μΩ Ω (Function.support fun t => ‖grad Ω x t‖ ^ 2) :=
    (integral_pos_iff_support_of_nonneg_ae hnn2 hInt).1 hpos2
  rw [support_norm_sq] at hsupp
  rw [phidens]
  refine (integral_pos_iff_support_of_nonneg_ae hnn hint).2 ?_
  rwa [support_phi_eq]

/-- **F4d, closed from `GradInj`**: strict convexity of the energy on the completion. -/
theorem strictConvexQ_of_gradInj (K : SOB1.Coef) (hInj : GradInj Ω) :
    StrictConvexQ K Ω := by
  intro x y hne
  have hgap := midpointGap K Ω x y
  have hxy : x - y ≠ 0 := sub_ne_zero.mpr hne
  have hc : (0 : ℝ) < K.c / K.a0 ^ 2 := div_pos K.c_pos (pow_pos K.a0_pos 2)
  have hpos : 0 < (K.c / K.a0 ^ 2) * phidens K (x - y) :=
    mul_pos hc (phidens_pos_of_gradInj K hInj (x - y) hxy)
  linarith

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/