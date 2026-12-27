import LCC17_There
/-! Turning space about the third axis changes no sum: what a turning arrow collects adds up to nothing. No smoothness is asked where the distance is on an edge. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near emb)
/-- a turn by θ about the third axis -/
noncomputable def rot (θ : ℝ) (x : Space) : Space := WithLp.toLp 2 ![Real.cos θ * x 0 - Real.sin θ * x 1, Real.sin θ * x 0 + Real.cos θ * x 1, x 2]
lemma rot_norm (θ : ℝ) (x : Space) : ‖rot θ x‖ = ‖x‖ := by
  rw [EuclideanSpace.norm_eq, EuclideanSpace.norm_eq, Fin.sum_univ_three, Fin.sum_univ_three]; congr 1
  simp only [Real.norm_eq_abs, sq_abs]
  change (Real.cos θ * x 0 - Real.sin θ * x 1) ^ 2 + (Real.sin θ * x 0 + Real.cos θ * x 1) ^ 2 + x 2 ^ 2 = _
  linear_combination (x 0 ^ 2 + x 1 ^ 2) * Real.sin_sq_add_cos_sq θ
noncomputable def rotI (θ : ℝ) : Space →ₗᵢ[ℝ] Space where
  toFun := rot θ
  map_add' x y := by ext i; fin_cases i <;> simp [rot] <;> ring
  map_smul' c x := by ext i; fin_cases i <;> simp [rot] <;> ring
  norm_map' := rot_norm θ
lemma rot_vol (θ : ℝ) : MeasurePreserving (rot θ) (volume : Measure Space) volume := ((rotI θ).toLinearIsometryEquiv rfl).measurePreserving
lemma rot_cd : ContDiff ℝ ∞ fun q : ℝ × Space => rot q.1 q.2 := by
  refine (contDiff_piLp 2).2 fun i => ?_
  have x : ∀ i : Fin 3, ContDiff ℝ ∞ fun q : ℝ × Space => q.2 i := fun i => (EuclideanSpace.proj (𝕜 := ℝ) i).contDiff.comp contDiff_snd
  have c : ContDiff ℝ ∞ fun q : ℝ × Space => Real.cos q.1 := Real.contDiff_cos.comp contDiff_fst
  have s : ContDiff ℝ ∞ fun q : ℝ × Space => Real.sin q.1 := Real.contDiff_sin.comp contDiff_fst
  fin_cases i
  · exact (c.mul (x 0)).sub (s.mul (x 1))
  · exact (s.mul (x 0)).add (c.mul (x 1))
  · exact x 2
/-- what along every turn is the slope of something that comes back sums to nothing -/
theorem turn_sum {F : Space → ℝ} (I : Integrable F) {Z : Set Space} (nZ : volume Z = 0) (h : ∀ x ∉ Z, ∃ Φ : ℝ → ℝ, ContDiff ℝ 1 Φ ∧ (∀ θ, deriv Φ θ = F (rot θ x)) ∧ Φ (2 * Real.pi) = Φ 0) : ∫ x, F x = 0 := by
  have p0 : 0 < 2 * Real.pi := by positivity
  set μ : Measure ℝ := volume.restrict (Ioc 0 (2 * Real.pi)) with hμ
  haveI : IsFiniteMeasure μ := ⟨by rw [hμ, Measure.restrict_apply_univ, Real.volume_Ioc]; exact ENNReal.ofReal_lt_top⟩
  have mp : MeasurePreserving (fun q : ℝ × Space => (q.1, rot q.1 q.2)) (μ.prod volume) (μ.prod volume) :=
    MeasurePreserving.skew_product (g := rot) (MeasurePreserving.id μ) rot_cd.continuous.measurable (.of_forall fun θ => (rot_vol θ).map_eq)
  have I2 : Integrable (fun q : ℝ × Space => F q.2) (μ.prod volume) := I.comp_snd μ
  have I3 : Integrable (fun q : ℝ × Space => F (rot q.1 q.2)) (μ.prod volume) := (mp.integrable_comp I2.aestronglyMeasurable).2 I2
  have a : ∫ θ, (∫ x : Space, F (rot θ x)) ∂μ = (2 * Real.pi) * ∫ x, F x := by
    have : ∀ θ, ∫ x : Space, F (rot θ x) = ∫ x, F x := fun θ => (rot_vol θ).integral_comp' (f := ((rotI θ).toLinearIsometryEquiv rfl).toMeasurableEquiv) F
    simp only [this]; rw [integral_const, smul_eq_mul, hμ, measureReal_restrict_apply_univ, Real.volume_real_Ioc_of_le p0.le, sub_zero]
  have b : ∫ θ, (∫ x : Space, F (rot θ x)) ∂μ = ∫ x : Space, (∫ θ, F (rot θ x) ∂μ) := integral_integral_swap I3
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using nZ
  have z : ∫ x : Space, (∫ θ, F (rot θ x) ∂μ) = 0 := by
    refine (integral_congr_ae (nz.mono fun x hx => ?_)).trans (integral_zero _ _)
    obtain ⟨Φ, c, d, e⟩ := h x hx
    change ∫ θ in Ioc 0 (2 * Real.pi), F (rot θ x) = 0
    rw [← intervalIntegral.integral_of_le p0.le]
    simp only [← d]
    rw [intervalIntegral.integral_deriv_eq_sub (fun θ _ => c.differentiable (by simp) θ) ((c.continuous_deriv (by simp)).intervalIntegrable _ _), e, sub_self]
  rw [b, z] at a
  exact (mul_eq_zero.1 a.symm).resolve_left p0.ne'
/-- the slope along a turn -/
lemma rot_d (t θ : ℝ) (x : Space) : HasDerivAt (fun θ => pt t (rot θ x)) (Fin.cons 0 fun i => ax i (pt t (rot θ x))) θ := by
  refine hasDerivAt_pi.2 fun c => ?_
  have c1 := Real.hasDerivAt_cos θ; have s1 := Real.hasDerivAt_sin θ
  refine Fin.cases ?_ (fun i => ?_) c
  · exact hasDerivAt_const θ t
  · fin_cases i
    · refine ((c1.mul_const (x 0)).sub (s1.mul_const (x 1))).congr_deriv ?_
      change -Real.sin θ * x 0 - Real.cos θ * x 1 = -(Real.sin θ * x 0 + Real.cos θ * x 1); ring
    · refine ((s1.mul_const (x 0)).add (c1.mul_const (x 1))).congr_deriv ?_
      change Real.cos θ * x 0 + -Real.sin θ * x 1 = Real.cos θ * x 0 - Real.sin θ * x 1; ring
    · exact hasDerivAt_const θ (x 2)
/-- A TURNING ARROW COLLECTS NOTHING -/
theorem turn_none {t : ℝ} {F : Space → ℝ} (I : Integrable F) (h : ∀ x ∉ Z0, ∃ ψ : Event → ℝ, (∀ y, ‖y‖ = ‖x‖ → ContDiffAt ℝ ∞ ψ (pt t y)) ∧ ∀ y, ‖y‖ = ‖x‖ → F y = ∑ l : Fin 3, zA l (pt t y) * D l.succ ψ (pt t y)) : ∫ x, F x = 0 := by
  refine turn_sum I Z0_null fun x hx => ?_
  obtain ⟨ψ, c, k⟩ := h x hx
  have cr : ContDiff ℝ ∞ fun θ => pt t (rot θ x) := pt_cd.comp (contDiff_const.prodMk (rot_cd.comp (contDiff_id.prodMk contDiff_const)))
  have dv : ∀ θ, HasDerivAt (fun θ => x 2 * ψ (pt t (rot θ x))) (F (rot θ x)) θ := fun θ => by
    have n := rot_norm θ x
    have a := (((c _ n).differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt θ (rot_d t θ x)).const_mul (x 2)
    refine a.congr_deriv ?_
    rw [k _ n]
    have : (Fin.cons 0 fun i => ax i (pt t (rot θ x)) : Event) = ∑ l : Fin 3, ax l (pt t (rot θ x)) • (Pi.single l.succ 1 : Event) := by
      ext c; refine Fin.cases ?_ (fun i => ?_) c
      · simp [Finset.sum_apply]
      · simp [Finset.sum_apply, Pi.single_apply, Fin.succ_inj]
    rw [this, map_sum, Finset.mul_sum]; refine Finset.sum_congr rfl fun l _ => ?_
    rw [map_smul, smul_eq_mul]; change x 2 * (_ * D l.succ ψ _) = x 2 * _ * _; ring
  refine ⟨fun θ => x 2 * ψ (pt t (rot θ x)), ?_, fun θ => (dv θ).deriv, ?_⟩
  · exact (contDiff_const.mul (contDiff_iff_contDiffAt.2 fun θ => (c _ (rot_norm θ x)).comp θ cr.contDiffAt)).of_le (by simp)
  · have : rot (2 * Real.pi) x = rot 0 x := by unfold rot; rw [Real.cos_two_pi, Real.sin_two_pi, Real.cos_zero, Real.sin_zero]
    change x 2 * ψ (pt t (rot (2 * Real.pi) x)) = _; rw [this]
end LCC17
