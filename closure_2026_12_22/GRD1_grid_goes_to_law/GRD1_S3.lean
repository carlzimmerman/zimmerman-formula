import GRD1_S2
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.Calculus.ContDiff.RCLike

/-! GRD1, target 2, third file: the angle average of a test function in space is a test function in (R, z), and pairs with lifted fields as it should. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PS

/-- (R, z) to space at angle t, a linear map -/
def Ls (s t : ℝ) : ℝ × ℝ →L[ℝ] Space :=
  (ContinuousLinearMap.fst ℝ ℝ ℝ).smulRight (pt (Real.cos t) (Real.sin t) 0) + (ContinuousLinearMap.snd ℝ ℝ ℝ).smulRight (pt 0 0 s)

theorem Ls_apply (s t : ℝ) (p : ℝ × ℝ) : Ls s t p = Ps s (p, t) := by
  ext i; fin_cases i <;> simp [Ls, Ps, pt, mul_comm]

theorem continuous_Ls (s : ℝ) : Continuous (Ls s) := by
  have h : Continuous fun t : ℝ => (Real.cos t, Real.sin t, (0:ℝ)) := by fun_prop
  have h2 : Continuous fun t : ℝ => pt (Real.cos t) (Real.sin t) 0 := continuous_pt.comp h
  have h3 := (ContinuousLinearMap.smulRightL ℝ (ℝ × ℝ) Space (ContinuousLinearMap.fst ℝ ℝ ℝ)).continuous.comp h2
  exact h3.add continuous_const

/-- the angle average on one side of the plane -/
def av (s : ℝ) (η : Space → ℝ) (p : ℝ × ℝ) : ℝ := ∫ t, η (Ps s (p, t)) ∂ang

section
variable {η : Space → ℝ} (hη : ContDiff ℝ 1 η) (hc : HasCompactSupport η)
include hη hc

theorem bounds : (∃ M, ∀ x, ‖η x‖ ≤ M) ∧ ∃ M, 0 ≤ M ∧ ∀ x, ‖fderiv ℝ η x‖ ≤ M := by
  obtain ⟨M, hM⟩ := hc.exists_bound_of_continuous hη.continuous
  obtain ⟨N, hN⟩ := (hc.fderiv (𝕜 := ℝ)).exists_bound_of_continuous (hη.continuous_fderiv one_ne_zero)
  exact ⟨⟨M, hM⟩, N, (norm_nonneg _).trans (hN 0), hN⟩

theorem av_bound (s : ℝ) : ∃ B, ∀ᵐ t ∂ang, ∀ p : ℝ × ℝ, ‖(fderiv ℝ η (Ps s (p, t))).comp (Ls s t)‖ ≤ B := by
  obtain ⟨-, M, hM0, hM⟩ := bounds hη hc
  obtain ⟨N, hN⟩ := (isCompact_Icc (a := -Real.pi) (b := Real.pi)).exists_bound_of_continuousOn (continuous_Ls s).continuousOn
  refine ⟨M * N, ?_⟩
  filter_upwards [ae_restrict_mem (μ := (volume : Measure ℝ)) (measurableSet_Ioo (a := -Real.pi) (b := Real.pi))] with t ht p
  exact (ContinuousLinearMap.opNorm_comp_le _ _).trans (mul_le_mul (hM _) (hN t (Ioo_subset_Icc_self ht)) (norm_nonneg _) hM0)

theorem cont_F' (s : ℝ) : Continuous fun q : (ℝ × ℝ) × ℝ => (fderiv ℝ η (Ps s q)).comp (Ls s q.2) :=
  ((hη.continuous_fderiv one_ne_zero).comp (continuous_Ps s)).clm_comp ((continuous_Ls s).comp continuous_snd)

theorem int_F' (s : ℝ) (p : ℝ × ℝ) : Integrable (fun t => (fderiv ℝ η (Ps s (p, t))).comp (Ls s t)) ang := by
  obtain ⟨B, hB⟩ := av_bound hη hc s
  refine Integrable.of_bound ((cont_F' hη hc s).comp (by fun_prop : Continuous fun t : ℝ => (p, t))).aestronglyMeasurable B ?_
  filter_upwards [hB] with t h using h p

theorem hasFDerivAt_av (s : ℝ) (p : ℝ × ℝ) :
    HasFDerivAt (av s η) (∫ t, (fderiv ℝ η (Ps s (p, t))).comp (Ls s t) ∂ang) p := by
  obtain ⟨B, hB⟩ := av_bound hη hc s
  obtain ⟨⟨M, hM⟩, -⟩ := bounds hη hc
  have hcont : ∀ p : ℝ × ℝ, Continuous fun t : ℝ => η (Ps s (p, t)) := fun p =>
    (hη.continuous.comp (continuous_Ps s)).comp (by fun_prop : Continuous fun t : ℝ => (p, t))
  refine hasFDerivAt_integral_of_dominated_of_fderiv_le (F' := fun p t => (fderiv ℝ η (Ps s (p, t))).comp (Ls s t))
    (bound := fun _ => B) (s := univ) univ_mem
    (Eventually.of_forall fun p => (hcont p).aestronglyMeasurable)
    (Integrable.of_bound (hcont p).aestronglyMeasurable M (Eventually.of_forall fun t => hM _))
    (int_F' hη hc s p).1 (hB.mono fun t h p _ => h p) (integrable_const _) (Eventually.of_forall fun t p _ => ?_)
  have h1 := (hη.differentiable one_ne_zero (Ps s (p, t))).hasFDerivAt
  have h2 : HasFDerivAt (fun p => Ps s (p, t)) (Ls s t) p := by
    have := (Ls s t).hasFDerivAt (x := p)
    simpa only [funext (Ls_apply s t)] using this
  exact h1.comp p h2

theorem contDiff_av (s : ℝ) : ContDiff ℝ 1 (av s η) := by
  obtain ⟨B, hB⟩ := av_bound hη hc s
  refine contDiff_one_iff_fderiv.2 ⟨fun p => (hasFDerivAt_av hη hc s p).differentiableAt, ?_⟩
  rw [funext fun p => (hasFDerivAt_av hη hc s p).fderiv]
  refine continuous_of_dominated (bound := fun _ => B) (fun p => (int_F' hη hc s p).1) (fun p => hB.mono fun t h => h p)
    (integrable_const _) (Eventually.of_forall fun t => ?_)
  exact (cont_F' hη hc s).comp (by fun_prop : Continuous fun p : ℝ × ℝ => (p, t))

theorem fderiv_av (s : ℝ) (p v : ℝ × ℝ) : fderiv ℝ (av s η) p v = ∫ t, fderiv ℝ η (Ps s (p, t)) (Ps s (v, t)) ∂ang := by
  rw [(hasFDerivAt_av hη hc s p).fderiv, ContinuousLinearMap.integral_apply (int_F' hη hc s p)]
  simp only [ContinuousLinearMap.comp_apply, Ls_apply]

theorem test_av {X Z : ℝ} (hX : 0 < X) (hZ : 0 < Z) (hs : tsupport η ⊆ Cy X Z) : Test X Z (fun p => av 1 η p + av (-1) η p) := by
  refine ⟨(contDiff_av hη hc 1).add (contDiff_av hη hc (-1)), ?_⟩
  obtain ⟨δ, hδ, h⟩ : ∃ δ > 0, ∀ x ∈ tsupport η, (cyl x).1 < X - δ ∧ (cyl x).2 < Z - δ := by
    rcases (tsupport η).eq_empty_or_nonempty with h0 | hne
    · exact ⟨1, one_pos, by simp [h0]⟩
    · have hcont : Continuous fun x : Space => min (X - (cyl x).1) (Z - (cyl x).2) := by
        have := continuous_cyl; fun_prop
      obtain ⟨x0, hx0, hmin⟩ := hc.isCompact.exists_isMinOn hne hcont.continuousOn
      have hp : 0 < min (X - (cyl x0).1) (Z - (cyl x0).2) := lt_min (sub_pos.2 (hs hx0).1) (sub_pos.2 (hs hx0).2)
      refine ⟨_, half_pos hp, fun x hx => ?_⟩
      have := isMinOn_iff.1 hmin x hx
      have h1 := this.trans (min_le_left _ _); have h2 := this.trans (min_le_right _ _)
      constructor <;> linarith
  refine ⟨δ, hδ, fun p hp => ?_⟩
  have key : ∀ s : ℝ, |s| = 1 → ∀ t, η (Ps s (p, t)) = 0 := by
    intro s hs t
    by_contra hne
    obtain ⟨h1, h2⟩ := h _ (subset_tsupport η hne)
    have e : √((p.1 * Real.cos t) ^ 2 + (p.1 * Real.sin t) ^ 2) = |p.1| := by
      rw [show (p.1 * Real.cos t) ^ 2 + (p.1 * Real.sin t) ^ 2 = p.1 ^ 2 * (Real.sin t ^ 2 + Real.cos t ^ 2) by ring,
        Real.sin_sq_add_cos_sq, mul_one, Real.sqrt_sq_eq_abs]
    simp only [cyl, Ps, pt0, pt1, pt2, e, abs_mul, hs, one_mul] at h1 h2
    rcases hp with hp | hp
    · linarith [le_abs_self p.1]
    · linarith [le_abs_self p.2]
  simp [av, key 1 (by simp), key (-1) (by simp)]

omit hη hc in
/-- a function of (R, |z|) against a test function -/
theorem pair_value {X Z : ℝ} (hZ : 0 < Z) {h : ℝ × ℝ → ℝ} (hi : IntegrableOn (fun x => h (cyl x) * η x) (Cy X Z)) :
    ∫ x in Cy X Z, h (cyl x) * η x = ∫ p, h p * (av 1 η p + av (-1) η p) ∂mu X Z := by
  obtain ⟨i1, i2, e⟩ := integral_Cy hZ hi
  have key : ∀ s : ℝ, |s| = 1 → Integrable (fun q => h (cyl (Ps s q)) * η (Ps s q)) (nu X Z) →
      Integrable (fun p => h p * av s η p) (mu X Z) ∧ ∫ q, h (cyl (Ps s q)) * η (Ps s q) ∂nu X Z = ∫ p, h p * av s η p ∂mu X Z := by
    intro s hs i
    have e1 : (fun p => ∫ t, h (cyl (Ps s (p, t))) * η (Ps s (p, t)) ∂ang) =ᵐ[mu X Z] fun p => h p * av s η p := by
      filter_upwards [ae_mu X Z] with p hp
      simp only [cyl_Ps hs hp.1.1 hp.2.1, av, integral_const_mul]
    exact ⟨i.integral_prod_left.congr e1, (integral_prod _ i).trans (integral_congr_ae e1)⟩
  obtain ⟨j1, f1⟩ := key 1 (by simp) i1
  obtain ⟨j2, f2⟩ := key (-1) (by simp) i2
  rw [e, f1, f2, ← integral_add j1 j2]
  simp only [mul_add]

omit hη hc in
theorem lift_Ps {s : ℝ} (hs : s = 1 ∨ s = -1) (H : ℝ × ℝ → Ve 2) {p : ℝ × ℝ} (h1 : 0 < p.1) (h2 : 0 < p.2) (t : ℝ) :
    lift H (Ps s (p, t)) = Ps s ((H p 0, H p 1), t) := by
  have ha : |s| = 1 := by rcases hs with rfl | rfl <;> simp
  have hc := cyl_Ps ha h1 h2 t
  have e2 : ((SignType.sign (s * p.2) : SignType) : ℝ) = s := by
    rcases hs with rfl | rfl
    · simp [sign_pos h2]
    · simp [Left.sign_neg, sign_pos h2]
  have e0 : p.1 * Real.cos t / p.1 = Real.cos t := by field_simp
  have e1 : p.1 * Real.sin t / p.1 = Real.sin t := by field_simp
  unfold lift
  rw [hc]
  ext i; fin_cases i
  · change H p 0 * (p.1 * Real.cos t / p.1) = H p 0 * Real.cos t; rw [e0]
  · change H p 0 * (p.1 * Real.sin t / p.1) = H p 0 * Real.sin t; rw [e1]
  · change H p 1 * ((SignType.sign (s * p.2) : SignType) : ℝ) = s * H p 1; rw [e2, mul_comm]

omit hη hc in
theorem inner_grad (v : Ve 2) (f : ℝ × ℝ → ℝ) (p : ℝ × ℝ) : inner ℝ v (grad f p) = fderiv ℝ f p (v 0, v 1) := by
  have e : ((v 0, v 1) : ℝ × ℝ) = v 0 • ((1, 0) : ℝ × ℝ) + v 1 • ((0, 1) : ℝ × ℝ) := by simp
  rw [e, map_add, map_smul, map_smul, PiLp.inner_apply, Fin.sum_univ_two]
  simp [grad, vec, mul_comm]

omit hη hc in
theorem inner_gradient (v x : Space) : inner ℝ v (gradient η x) = fderiv ℝ η x v := by
  rw [real_inner_comm]; exact InnerProductSpace.toDual_symm_apply

/-- a lifted field against the gradient of a test function -/
theorem pair_field {X Z : ℝ} (hZ : 0 < Z) {H : ℝ × ℝ → Ve 2}
    (hi : IntegrableOn (fun x => inner ℝ (lift H x) (gradient η x)) (Cy X Z)) :
    ∫ x in Cy X Z, inner ℝ (lift H x) (gradient η x) = ∫ p, inner ℝ (H p) (grad (fun p => av 1 η p + av (-1) η p) p) ∂mu X Z := by
  obtain ⟨i1, i2, e⟩ := integral_Cy hZ hi
  have key : ∀ s : ℝ, s = 1 ∨ s = -1 → Integrable (fun q => inner ℝ (lift H (Ps s q)) (gradient η (Ps s q))) (nu X Z) →
      Integrable (fun p => fderiv ℝ (av s η) p (H p 0, H p 1)) (mu X Z) ∧
      ∫ q, inner ℝ (lift H (Ps s q)) (gradient η (Ps s q)) ∂nu X Z = ∫ p, fderiv ℝ (av s η) p (H p 0, H p 1) ∂mu X Z := by
    intro s hs i
    have e1 : (fun p => ∫ t, inner ℝ (lift H (Ps s (p, t))) (gradient η (Ps s (p, t))) ∂ang)
        =ᵐ[mu X Z] fun p => fderiv ℝ (av s η) p (H p 0, H p 1) := by
      filter_upwards [ae_mu X Z] with p hp
      rw [fderiv_av hη hc]
      simp only [inner_gradient, lift_Ps hs H hp.1.1 hp.2.1]
    exact ⟨i.integral_prod_left.congr e1, (integral_prod _ i).trans (integral_congr_ae e1)⟩
  obtain ⟨j1, f1⟩ := key 1 (Or.inl rfl) i1
  obtain ⟨j2, f2⟩ := key (-1) (Or.inr rfl) i2
  rw [e, f1, f2, ← integral_add j1 j2]
  refine integral_congr_ae (Eventually.of_forall fun p => ?_)
  have ea := ((contDiff_av hη hc 1).differentiable one_ne_zero p).hasFDerivAt.add
    ((contDiff_av hη hc (-1)).differentiable one_ne_zero p).hasFDerivAt
  have ea' : fderiv ℝ (fun p => av 1 η p + av (-1) η p) p = fderiv ℝ (av 1 η) p + fderiv ℝ (av (-1) η) p := ea.fderiv
  simp only [inner_grad, ea', _root_.add_apply]
end

end GRD1.PS
#print axioms GRD1.PS.pair_field
#print axioms GRD1.PS.test_av
