import GRD1_S3
import Mathlib.Analysis.Calculus.Rademacher
import Mathlib.Analysis.Calculus.Deriv.Abs
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension

/-! GRD1, target 2, fourth file: for a C^1 function f of (R, z) the lift of its gradient is the weak gradient of f(R, |z|) in the cylinder. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PS

/-- the part of a vector across the axis -/
def across (x : Space) : Ve 2 := vec (x 0) (x 1)
theorem norm_across (x : Space) : ‖across x‖ = (cyl x).1 := by
  rw [EuclideanSpace.norm_eq, Fin.sum_univ_two]; simp [across, vec, cyl]
theorem norm_across_le (x : Space) : ‖across x‖ ≤ ‖x‖ := by
  rw [norm_across, EuclideanSpace.norm_eq, Fin.sum_univ_three]
  refine Real.sqrt_le_sqrt ?_
  simp only [Real.norm_eq_abs, sq_abs]; nlinarith [sq_nonneg (x 2)]
theorem across_sub (x y : Space) : across (x - y) = across x - across y := by
  ext i; fin_cases i <;> simp [across, vec]

theorem lipschitz_cyl : LipschitzWith 1 cyl := by
  refine LipschitzWith.of_dist_le_mul fun x y => ?_
  rw [NNReal.coe_one, one_mul, Prod.dist_eq, dist_eq_norm x y]
  refine max_le ?_ ?_
  · rw [← norm_across, ← norm_across, Real.dist_eq]
    refine (abs_norm_sub_norm_le _ _).trans ?_
    rw [← across_sub]; exact norm_across_le _
  · rw [Real.dist_eq]
    refine (abs_abs_sub_abs_le_abs_sub (x 2) (y 2)).trans ?_
    exact PiLp.norm_apply_le (x - y) 2

theorem lineDeriv_cyl {f : ℝ × ℝ → ℝ} {x : Space} (hf : DifferentiableAt ℝ f (cyl x)) (h1 : 0 < (cyl x).1) (h2 : 0 < (cyl x).2)
    (v : Space) : lineDeriv ℝ (fun x => f (cyl x)) x v = inner ℝ (lift (grad f) x) v := by
  refine HasLineDerivAt.lineDeriv ?_
  change 0 < √(x 0 ^ 2 + x 1 ^ 2) at h1
  change 0 < |x 2| at h2
  have l : ∀ i : Fin 3, HasDerivAt (fun t : ℝ => x i + t * v i) (v i) 0 := fun i => by
    simpa using ((hasDerivAt_id (0:ℝ)).mul_const (v i)).const_add (x i)
  have d1 : HasDerivAt (fun t : ℝ => √((x 0 + t * v 0) ^ 2 + (x 1 + t * v 1) ^ 2))
      ((x 0 * v 0 + x 1 * v 1) / √(x 0 ^ 2 + x 1 ^ 2)) 0 := by
    have h := (((l 0).pow 2).add ((l 1).pow 2)).sqrt (by simpa using (Real.sqrt_pos.1 h1).ne')
    refine h.congr_deriv ?_
    simp only [Pi.add_apply, Pi.pow_apply, zero_mul, add_zero]
    field_simp
    simp
    ring
  have d2 : HasDerivAt (fun t : ℝ => |x 2 + t * v 2|) ((SignType.sign (x 2) : ℝ) * v 2) 0 := by
    have h := hasDerivAt_abs (abs_pos.1 h2)
    have h' : HasDerivAt (fun y : ℝ => |y|) (SignType.sign (x 2) : ℝ) (x 2 + 0 * v 2) := by simpa using h
    exact h'.comp (0:ℝ) (l 2)
  have d := d1.prodMk d2
  have hf' : HasFDerivAt f (fderiv ℝ f (cyl x)) (√((x 0 + 0 * v 0) ^ 2 + (x 1 + 0 * v 1) ^ 2), |x 2 + 0 * v 2|) := by
    have := hf.hasFDerivAt
    simpa [cyl] using this
  have hc := hf'.comp_hasDerivAt (0:ℝ) d
  unfold HasLineDerivAt
  refine HasDerivAt.congr_deriv (f := fun t : ℝ => f (cyl (x + t • v))) hc ?_
  set a := (x 0 * v 0 + x 1 * v 1) / √(x 0 ^ 2 + x 1 ^ 2) with ha
  set b := (SignType.sign (x 2) : ℝ) * v 2 with hb
  have e : ((a, b) : ℝ × ℝ) = a • ((1, 0) : ℝ × ℝ) + b • ((0, 1) : ℝ × ℝ) := by simp
  rw [e, map_add, map_smul, map_smul, PiLp.inner_apply, Fin.sum_univ_three]
  change a * fderiv ℝ f (cyl x) (1, 0) + b * fderiv ℝ f (cyl x) (0, 1)
    = v 0 * (fderiv ℝ f (cyl x) (1, 0) * (x 0 / √(x 0 ^ 2 + x 1 ^ 2))) + v 1 * (fderiv ℝ f (cyl x) (1, 0) * (x 1 / √(x 0 ^ 2 + x 1 ^ 2)))
      + v 2 * (fderiv ℝ f (cyl x) (0, 1) * (SignType.sign (x 2) : ℝ))
  rw [ha, hb]; ring

section
variable {η : Space → ℝ} (hη : ContDiff ℝ 1 η) (hc : HasCompactSupport η) {X Z : ℝ} (hs : tsupport η ⊆ Cy X Z)

theorem eta_zero (hs : tsupport η ⊆ Cy X Z) {x : Space} (hx : x ∉ Cy X Z) : η x = 0 := image_eq_zero_of_notMem_tsupport fun h => hx (hs h)
theorem fderiv_zero (hs : tsupport η ⊆ Cy X Z) {x : Space} (hx : x ∉ Cy X Z) : fderiv ℝ η x = 0 :=
  image_eq_zero_of_notMem_tsupport fun h => hx (hs (tsupport_fderiv_subset ℝ h))
theorem gradient_zero (hs : tsupport η ⊆ Cy X Z) {x : Space} (hx : x ∉ Cy X Z) : gradient η x = 0 := by
  unfold gradient; rw [fderiv_zero hs hx, map_zero]

include hη hc hs

theorem weak_compact (hZ : 0 < Z) {f : ℝ × ℝ → ℝ} (hf : ContDiff ℝ 1 f) (hfc : HasCompactSupport f) (u : Space) :
    ∫ x in Cy X Z, f (cyl x) * inner ℝ (gradient η x) u = - ∫ x in Cy X Z, η x * inner ℝ (lift (grad f) x) u := by
  obtain ⟨C, hC⟩ := ContDiff.lipschitzWith_of_hasCompactSupport hfc hf one_ne_zero
  obtain ⟨D, hD⟩ := ContDiff.lipschitzWith_of_hasCompactSupport hc hη one_ne_zero
  have h := LipschitzWith.integral_lineDeriv_mul_eq (μ := volume) (hC.comp lipschitz_cyl) hD hc u
  have e1 : ∫ x in Cy X Z, η x * inner ℝ (lift (grad f) x) u = ∫ x, lineDeriv ℝ (f ∘ cyl) x u * η x := by
    have h0 : ∫ x in Cy X Z, lineDeriv ℝ (f ∘ cyl) x u * η x = ∫ x, lineDeriv ℝ (f ∘ cyl) x u * η x :=
      setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by rw [eta_zero hs hx, mul_zero]
    rw [← h0]
    refine integral_congr_ae ?_
    filter_upwards [ae_Cy (X := X) hZ] with x hx
    have := lineDeriv_cyl (hf.differentiable one_ne_zero (cyl x)) hx.1 hx.2 u
    change _ = lineDeriv ℝ (fun x => f (cyl x)) x u * η x
    rw [this, mul_comm]
  have e2 : ∫ x in Cy X Z, f (cyl x) * inner ℝ (gradient η x) u = - ∫ x, lineDeriv ℝ η x (-u) * (f ∘ cyl) x := by
    have h0 : ∫ x in Cy X Z, lineDeriv ℝ η x (-u) * (f ∘ cyl) x = ∫ x, lineDeriv ℝ η x (-u) * (f ∘ cyl) x :=
      setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by
        rw [(hη.differentiable one_ne_zero x).lineDeriv_eq_fderiv, fderiv_zero hs hx]; simp
    rw [← h0, ← integral_neg]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [Function.comp_apply]
    rw [(hη.differentiable one_ne_zero x).lineDeriv_eq_fderiv, map_neg, real_inner_comm, inner_gradient]; ring
  rw [e1, e2, h]

theorem weak_smooth (hX : 0 < X) (hZ : 0 < Z) {f : ℝ × ℝ → ℝ} (hf : ContDiff ℝ 1 f) (u : Space) :
    ∫ x in Cy X Z, f (cyl x) * inner ℝ (gradient η x) u = - ∫ x in Cy X Z, η x * inner ℝ (lift (grad f) x) u := by
  let χ : ContDiffBump (0 : ℝ × ℝ) := ⟨X + Z, X + Z + 1, by linarith, by linarith⟩
  have h := weak_compact hη hc hs hZ (f := fun p => χ p * f p) (χ.contDiff.mul hf) (χ.hasCompactSupport.mul_right) u
  have hin : ∀ x ∈ Cy X Z, cyl x ∈ Metric.ball (0 : ℝ × ℝ) (X + Z) := by
    rintro x ⟨h1, h2⟩
    rw [mem_ball_zero_iff, Prod.norm_def]
    refine max_lt ?_ ?_
    · simp only [cyl, Real.norm_eq_abs, abs_of_nonneg (Real.sqrt_nonneg _)]; linarith
    · simp only [cyl, Real.norm_eq_abs, abs_abs]; linarith
  have e : ∀ x ∈ Cy X Z, (fun p => χ p * f p) =ᶠ[𝓝 (cyl x)] f := by
    intro x hx
    filter_upwards [Metric.isOpen_ball.mem_nhds (hin x hx)] with p hp
    rw [χ.one_of_mem_closedBall (Metric.ball_subset_closedBall hp), one_mul]
  have a1 : ∫ x in Cy X Z, (χ (cyl x) * f (cyl x)) * inner ℝ (gradient η x) u = ∫ x in Cy X Z, f (cyl x) * inner ℝ (gradient η x) u := by
    refine setIntegral_congr_fun (measurableSet_Cy X Z) fun x hx => ?_
    have h1 : χ (cyl x) * f (cyl x) = f (cyl x) := (e x hx).eq_of_nhds
    simp only [h1]
  have a2 : ∫ x in Cy X Z, η x * inner ℝ (lift (grad fun p => χ p * f p) x) u = ∫ x in Cy X Z, η x * inner ℝ (lift (grad f) x) u := by
    refine setIntegral_congr_fun (measurableSet_Cy X Z) fun x hx => ?_
    have h1 : lift (grad fun p => χ p * f p) x = lift (grad f) x := by simp only [lift, grad, (e x hx).fderiv_eq]
    simp only [h1]
  rw [← a1, ← a2]; exact h
end

end GRD1.PS
#print axioms GRD1.PS.weak_smooth
