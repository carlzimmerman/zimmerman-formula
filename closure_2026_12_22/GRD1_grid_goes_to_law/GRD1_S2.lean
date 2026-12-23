import GRD1_S1

/-! GRD1, target 2, second file: functions of (R, |z|) on the cylinder, and the lift of a field. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PS

instance (X : ℝ) : IsFiniteMeasure (muR X) := by
  unfold muR
  refine isFiniteMeasure_withDensity_ofReal ?_
  have h : IntegrableOn (fun R : ℝ => R) (Ioo 0 X) :=
    (continuous_id.integrableOn_Icc (a := 0) (b := X)).mono_set Ioo_subset_Icc_self
  exact h.2
instance (X Z : ℝ) : IsFiniteMeasure (mu X Z) := by unfold mu; infer_instance
instance (X Z : ℝ) : IsFiniteMeasure (nu X Z) := by unfold nu; infer_instance

theorem ae_mu (X Z : ℝ) : ∀ᵐ p ∂mu X Z, (0 < p.1 ∧ p.1 < X) ∧ 0 < p.2 ∧ p.2 < Z := by
  have h1 : ∀ᵐ R ∂muR X, R ∈ Ioo 0 X :=
    (withDensity_absolutelyContinuous _ _).ae_le (ae_restrict_mem measurableSet_Ioo)
  have h2 : ∀ᵐ z ∂(volume.restrict (Ioo 0 Z) : Measure ℝ), z ∈ Ioo 0 Z := ae_restrict_mem measurableSet_Ioo
  have h3 := (Measure.quasiMeasurePreserving_fst (μ := muR X) (ν := volume.restrict (Ioo 0 Z))).ae h1
  have h4 := (Measure.quasiMeasurePreserving_snd (μ := muR X) (ν := volume.restrict (Ioo 0 Z))).ae h2
  filter_upwards [h3, h4] with p a b using ⟨a, b⟩

theorem ae_nu (X Z : ℝ) : ∀ᵐ q ∂nu X Z, 0 < q.1.1 ∧ 0 < q.1.2 := by
  have h := (Measure.quasiMeasurePreserving_fst (μ := mu X Z) (ν := ang)).ae (ae_mu X Z)
  filter_upwards [h] with q a using ⟨a.1.1, a.2.1⟩

theorem cyl_Ps {s : ℝ} (hs : |s| = 1) {p : ℝ × ℝ} (h1 : 0 < p.1) (h2 : 0 < p.2) (t : ℝ) : cyl (Ps s (p, t)) = p := by
  have e : √((p.1 * Real.cos t) ^ 2 + (p.1 * Real.sin t) ^ 2) = p.1 := by
    rw [show (p.1 * Real.cos t) ^ 2 + (p.1 * Real.sin t) ^ 2 = p.1 ^ 2 * (Real.sin t ^ 2 + Real.cos t ^ 2) by ring,
      Real.sin_sq_add_cos_sq, mul_one, Real.sqrt_sq h1.le]
  simp only [cyl, Ps, pt0, pt1, pt2, e, abs_mul, hs, one_mul, abs_of_pos h2]

theorem continuous_cyl : Continuous cyl := by
  have h0 := continuous_coord 0; have h1 := continuous_coord 1; have h2 := continuous_coord 2
  unfold cyl; fun_prop

/-- 4 pi -/
def kap : ENNReal := ang univ + ang univ
theorem kap_ne : kap ≠ ⊤ := ENNReal.add_ne_top.2 ⟨measure_ne_top _ _, measure_ne_top _ _⟩

theorem map_cyl {X Z : ℝ} (hZ : 0 < Z) : (volume.restrict (Cy X Z)).map cyl = kap • mu X Z := by
  have h : ∀ s : ℝ, |s| = 1 → ((nu X Z).map (Ps s)).map cyl = ang univ • mu X Z := by
    intro s hs
    rw [Measure.map_map continuous_cyl.measurable (continuous_Ps s).measurable, ← Measure.map_fst_prod]
    refine Measure.map_congr ?_
    filter_upwards [ae_nu X Z] with q hq using cyl_Ps hs hq.1 hq.2 q.2
  rw [restrict_Cy hZ, Measure.map_add _ _ continuous_cyl.measurable, h 1 (by simp), h (-1) (by simp), ← add_smul]; rfl

theorem ae_Cy {X Z : ℝ} (hZ : 0 < Z) : ∀ᵐ x ∂volume.restrict (Cy X Z), 0 < (cyl x).1 ∧ 0 < (cyl x).2 := by
  refine ae_of_ae_map continuous_cyl.measurable.aemeasurable (p := fun p : ℝ × ℝ => 0 < p.1 ∧ 0 < p.2) ?_
  rw [map_cyl hZ]
  refine Measure.ae_smul_measure ?_ _
  filter_upwards [ae_mu X Z] with p hp using ⟨hp.1.1, hp.2.1⟩

theorem finite_Cy {X Z : ℝ} (hZ : 0 < Z) : IsFiniteMeasure (volume.restrict (Cy X Z)) := by
  rw [restrict_Cy hZ]; infer_instance

section
variable {E : Type*} [NormedAddCommGroup E] {X Z : ℝ}

theorem aesm_cyl (hZ : 0 < Z) {h : ℝ × ℝ → E} (hh : AEStronglyMeasurable h (mu X Z)) :
    AEStronglyMeasurable (fun x => h (cyl x)) (volume.restrict (Cy X Z)) := by
  have h2 : AEStronglyMeasurable h ((volume.restrict (Cy X Z)).map cyl) := by rw [map_cyl hZ]; exact hh.smul_measure _
  exact h2.comp_measurable continuous_cyl.measurable

theorem memLp_cyl (hZ : 0 < Z) {h : ℝ × ℝ → E} (hh : MemLp h 2 (mu X Z)) :
    MemLp (fun x => h (cyl x)) 2 (volume.restrict (Cy X Z)) := by
  have h2 : MemLp h 2 ((volume.restrict (Cy X Z)).map cyl) := by rw [map_cyl hZ]; exact hh.smul_measure kap_ne
  exact h2.comp_of_map continuous_cyl.measurable.aemeasurable

theorem integral_cyl [NormedSpace ℝ E] (hZ : 0 < Z) {h : ℝ × ℝ → E} (hh : AEStronglyMeasurable h (mu X Z)) :
    ∫ x in Cy X Z, h (cyl x) = kap.toReal • ∫ p, h p ∂mu X Z := by
  have h2 : AEStronglyMeasurable h ((volume.restrict (Cy X Z)).map cyl) := by rw [map_cyl hZ]; exact hh.smul_measure _
  rw [← integral_map continuous_cyl.measurable.aemeasurable h2, map_cyl hZ, integral_smul_measure]

theorem integral_Cy [NormedSpace ℝ E] (hZ : 0 < Z) {F : Space → E} (hF : IntegrableOn F (Cy X Z)) :
    Integrable (fun q => F (Ps 1 q)) (nu X Z) ∧ Integrable (fun q => F (Ps (-1) q)) (nu X Z) ∧
    ∫ x in Cy X Z, F x = (∫ q, F (Ps 1 q) ∂nu X Z) + ∫ q, F (Ps (-1) q) ∂nu X Z := by
  unfold IntegrableOn at hF
  rw [restrict_Cy hZ] at hF ⊢
  obtain ⟨h1, h2⟩ := integrable_add_measure.1 hF
  refine ⟨h1.comp_measurable (continuous_Ps _).measurable, h2.comp_measurable (continuous_Ps _).measurable, ?_⟩
  rw [integral_add_measure h1 h2, integral_map (continuous_Ps _).measurable.aemeasurable h1.1,
    integral_map (continuous_Ps _).measurable.aemeasurable h2.1]
end

/-! ### the lift -/

theorem sq_div_le (a b : ℝ) : (a / √(a ^ 2 + b ^ 2)) ^ 2 + (b / √(a ^ 2 + b ^ 2)) ^ 2 ≤ 1 := by
  rw [div_pow, div_pow, ← add_div, Real.sq_sqrt (by positivity)]
  exact div_self_le_one _

theorem norm_lift_le (H : ℝ × ℝ → Ve 2) (x : Space) : ‖lift H x‖ ≤ ‖H (cyl x)‖ := by
  refine (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).1 ?_
  rw [EuclideanSpace.norm_sq_eq, EuclideanSpace.norm_sq_eq, Fin.sum_univ_three, Fin.sum_univ_two]
  simp only [Real.norm_eq_abs, sq_abs]
  change (H (cyl x) 0 * (x 0 / √(x 0 ^ 2 + x 1 ^ 2))) ^ 2 + (H (cyl x) 0 * (x 1 / √(x 0 ^ 2 + x 1 ^ 2))) ^ 2
    + (H (cyl x) 1 * (SignType.sign (x 2) : ℝ)) ^ 2 ≤ _
  have h1 := sq_div_le (x 0) (x 1)
  have h2 : ((SignType.sign (x 2) : ℝ)) ^ 2 ≤ 1 := by
    rcases lt_trichotomy (x 2) 0 with h | h | h
    · simp [sign_neg h]
    · simp [h]
    · simp [sign_pos h]
  rw [mul_pow, mul_pow, mul_pow]
  nlinarith [mul_le_mul_of_nonneg_left h1 (sq_nonneg (H (cyl x) 0)), mul_le_mul_of_nonneg_left h2 (sq_nonneg (H (cyl x) 1))]

theorem lift_sub (G H : ℝ × ℝ → Ve 2) (x : Space) : lift (fun p => G p - H p) x = lift G x - lift H x := by
  ext i; fin_cases i <;> simp [lift, sub_mul]

/-- off the axis and the plane the lift keeps length -/
theorem norm_lift (H : ℝ × ℝ → Ve 2) {x : Space} (h1 : 0 < (cyl x).1) (h2 : 0 < (cyl x).2) : ‖lift H x‖ = ‖H (cyl x)‖ := by
  refine (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).1 ?_
  rw [EuclideanSpace.norm_sq_eq, EuclideanSpace.norm_sq_eq, Fin.sum_univ_three, Fin.sum_univ_two]
  simp only [Real.norm_eq_abs, sq_abs]
  change 0 < √(x 0 ^ 2 + x 1 ^ 2) at h1
  change 0 < |x 2| at h2
  change (H (cyl x) 0 * (x 0 / √(x 0 ^ 2 + x 1 ^ 2))) ^ 2 + (H (cyl x) 0 * (x 1 / √(x 0 ^ 2 + x 1 ^ 2))) ^ 2
    + (H (cyl x) 1 * (SignType.sign (x 2) : ℝ)) ^ 2 = _
  have e1 : (x 0 / √(x 0 ^ 2 + x 1 ^ 2)) ^ 2 + (x 1 / √(x 0 ^ 2 + x 1 ^ 2)) ^ 2 = 1 := by
    rw [div_pow, div_pow, ← add_div, Real.sq_sqrt (by positivity)]
    exact div_self (Real.sqrt_pos.1 h1).ne'
  have e2 : ((SignType.sign (x 2) : ℝ)) ^ 2 = 1 := by
    rcases (abs_pos.1 h2).lt_or_gt with h | h
    · simp [sign_neg h]
    · simp [sign_pos h]
  rw [mul_pow, mul_pow, mul_pow, e2, ← mul_add, e1]; ring

theorem Df_lift (K : SOB1.Coef) (G : ℝ × ℝ → Ve 2) {x : Space} (h1 : 0 < (cyl x).1) (h2 : 0 < (cyl x).2) :
    K.Df (lift G x) = lift (fun p => K.Df (G p)) x := by
  unfold SOB1.Coef.Df
  have e : ‖K.a0⁻¹ • lift G x‖ = ‖K.a0⁻¹ • G (cyl x)‖ := by rw [norm_smul, norm_smul, norm_lift G h1 h2]
  rw [e]
  ext i; fin_cases i <;> simp [lift, mul_assoc]

theorem aesm_lift {X Z : ℝ} (hZ : 0 < Z) {H : ℝ × ℝ → Ve 2} (hH : AEStronglyMeasurable H (mu X Z)) :
    AEStronglyMeasurable (lift H) (volume.restrict (Cy X Z)) := by
  have hc : ∀ i : Fin 2, AEStronglyMeasurable (fun x => H (cyl x) i) (volume.restrict (Cy X Z)) := fun i =>
    (by fun_prop : Continuous fun v : Ve 2 => v i).comp_aestronglyMeasurable (aesm_cyl hZ hH)
  have m : ∀ i : Fin 3, Measurable fun x : Space => x i := fun i => (continuous_coord i).measurable
  have mR : Measurable fun x : Space => (cyl x).1 := measurable_fst.comp continuous_cyl.measurable
  have ms : Measurable fun x : Space => ((SignType.sign (x 2) : SignType) : ℝ) :=
by
    have e : (fun x : Space => ((SignType.sign (x 2) : SignType) : ℝ)) = fun x => if 0 < x 2 then (1:ℝ) else if x 2 < 0 then -1 else 0 := by
      funext x
      rcases lt_trichotomy (x 2) 0 with h | h | h
      · simp [sign_neg h, h, h.not_gt]
      · simp [h]
      · simp [sign_pos h, h]
    rw [e]
    exact Measurable.ite (measurableSet_lt measurable_const (m 2)) measurable_const
      (Measurable.ite (measurableSet_lt (m 2) measurable_const) measurable_const measurable_const)
  unfold lift
  refine (PiLp.continuous_toLp 2 (fun _ : Fin 3 => ℝ)).comp_aestronglyMeasurable (aemeasurable_pi_iff.2 fun i => AEStronglyMeasurable.aemeasurable ?_).aestronglyMeasurable
  fin_cases i
  · exact (hc 0).mul ((m 0).div mR).aestronglyMeasurable
  · exact (hc 0).mul ((m 1).div mR).aestronglyMeasurable
  · exact (hc 1).mul ms.aestronglyMeasurable

theorem memLp_lift {X Z : ℝ} (hZ : 0 < Z) {H : ℝ × ℝ → Ve 2} (hH : MemLp H 2 (mu X Z)) :
    MemLp (lift H) 2 (volume.restrict (Cy X Z)) :=
  (memLp_cyl hZ hH).of_le (aesm_lift hZ hH.1) (Eventually.of_forall (norm_lift_le H))

end GRD1.PS
#print axioms GRD1.PS.memLp_lift
