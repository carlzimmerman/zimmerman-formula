import GRD1_S4
import GRD1_Statement2

/-! GRD1, target 2, last file: the solution in (R, z) is a solution in space. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PS

section
variable {E : Type*} [NormedAddCommGroup E] {X Z : ℝ}

/-- a continuous function is square integrable in the cylinder -/
theorem memLp_cont {h : ℝ × ℝ → E} (hh : Continuous h) (hm : AEStronglyMeasurable h (mu X Z)) : MemLp h 2 (mu X Z) := by
  obtain ⟨C, hC⟩ := ((isCompact_Icc (a := (0:ℝ)) (b := X)).prod (isCompact_Icc (a := (0:ℝ)) (b := Z))).exists_bound_of_continuousOn hh.continuousOn
  refine MemLp.of_bound hm C ?_
  filter_upwards [ae_mu X Z] with p hp using hC p ⟨⟨hp.1.1.le, hp.1.2.le⟩, hp.2.1.le, hp.2.2.le⟩

/-- mean-square small is small in the mean -/
theorem mean_le {h : ℝ × ℝ → E} (hm : MemLp h 2 (mu X Z)) {ε : ℝ} (hε : 0 < ε) (he : eLpNorm h 2 (mu X Z) ≤ ENNReal.ofReal ε) :
    ∫ p, ‖h p‖ ∂mu X Z ≤ ε * (mu X Z univ ^ (1 / (1 : ENNReal).toReal - 1 / (2 : ENNReal).toReal)).toReal := by
  have h1 := eLpNorm_le_eLpNorm_mul_rpow_measure_univ (μ := mu X Z) (p := 1) (q := 2) (by norm_num) hm.1
  have h2 : eLpNorm h 1 (mu X Z) ≤ ENNReal.ofReal ε * mu X Z univ ^ (1 / (1 : ENNReal).toReal - 1 / (2 : ENNReal).toReal) :=
    h1.trans (by gcongr)
  rw [integral_norm_eq_lintegral_enorm hm.1, ← eLpNorm_one_eq_lintegral_enorm]
  refine (ENNReal.toReal_mono (ENNReal.mul_ne_top ENNReal.ofReal_ne_top (ENNReal.rpow_ne_top_of_nonneg (by norm_num) (measure_ne_top _ _))) h2).trans ?_
  rw [ENNReal.toReal_mul, ENNReal.toReal_ofReal hε.le]
end

theorem continuous_grad {f : ℝ × ℝ → ℝ} (hf : ContDiff ℝ 1 f) : Continuous (grad f) := by
  have h := hf.continuous_fderiv one_ne_zero
  refine (PiLp.continuous_toLp 2 (fun _ : Fin 2 => ℝ)).comp (continuous_pi fun i => ?_)
  fin_cases i
  · exact h.clm_apply continuous_const
  · exact h.clm_apply continuous_const

section
variable {η : Space → ℝ} (hη : ContDiff ℝ 1 η) (hc : HasCompactSupport η) {X Z : ℝ} (hZ : 0 < Z)
include hη hc hZ

theorem memLp_eta : MemLp η 2 (volume.restrict (Cy X Z)) := by
  have := finite_Cy (X := X) hZ
  obtain ⟨⟨M, hM⟩, -⟩ := bounds hη hc
  exact MemLp.of_bound hη.continuous.aestronglyMeasurable M (Eventually.of_forall hM)

omit hc hZ in
theorem continuous_gradient : Continuous (gradient η) :=
  (InnerProductSpace.toDual ℝ Space).symm.continuous.comp (hη.continuous_fderiv one_ne_zero)

omit hZ in
theorem gradient_bound : ∃ N, 0 ≤ N ∧ ∀ x, ‖gradient η x‖ ≤ N := by
  obtain ⟨-, N, hN0, hN⟩ := bounds hη hc
  exact ⟨N, hN0, fun x => by unfold gradient; rw [LinearIsometryEquiv.norm_map]; exact hN x⟩

theorem memLp_gradient : MemLp (gradient η) 2 (volume.restrict (Cy X Z)) := by
  have := finite_Cy (X := X) hZ
  obtain ⟨N, -, hN⟩ := gradient_bound hη hc
  exact MemLp.of_bound (continuous_gradient hη).aestronglyMeasurable N (Eventually.of_forall hN)

theorem int_value {w : ℝ × ℝ → ℝ} (hw : MemLp w 2 (mu X Z)) (u : Space) :
    IntegrableOn (fun x => w (cyl x) * inner ℝ (gradient η x) u) (Cy X Z) :=
  (memLp_cyl hZ hw).integrable_mul ((memLp_gradient hη hc hZ).inner_const u)

theorem int_field {G : ℝ × ℝ → Ve 2} (hG : MemLp G 2 (mu X Z)) (u : Space) :
    IntegrableOn (fun x => η x * inner ℝ (lift G x) u) (Cy X Z) :=
  (memLp_eta hη hc hZ).integrable_mul ((memLp_lift hZ hG).inner_const u)

theorem weak_potential (hX : 0 < X) (hs : tsupport η ⊆ Cy X Z) {b w : ℝ × ℝ → ℝ} (hb : ContDiff ℝ 1 b) {G : ℝ × ℝ → Ve 2}
    (hP : Potential X Z b w G) (u : Space) :
    ∫ x in Cy X Z, w (cyl x) * inner ℝ (gradient η x) u = - ∫ x in Cy X Z, η x * inner ℝ (lift G x) u := by
  obtain ⟨hw, hG, hap⟩ := hP
  obtain ⟨⟨M, hM⟩, -⟩ := bounds hη hc
  obtain ⟨N, hN0, hN⟩ := gradient_bound hη hc
  have hM0 : 0 ≤ M := (norm_nonneg _).trans (hM 0)
  set S := (mu X Z univ ^ (1 / (1 : ENNReal).toReal - 1 / (2 : ENNReal).toReal)).toReal
  have hS : 0 ≤ S := ENNReal.toReal_nonneg
  set k := kap.toReal
  have hk : 0 ≤ k := ENNReal.toReal_nonneg
  set D := (∫ x in Cy X Z, w (cyl x) * inner ℝ (gradient η x) u) + ∫ x in Cy X Z, η x * inner ℝ (lift G x) u with hD
  set A := (N * ‖u‖) * (k * S) + (M * ‖u‖) * (k * S)
  have hA : 0 ≤ A := by positivity
  have key : ∀ ε > 0, |D| ≤ A * ε := by
    intro ε hε
    obtain ⟨φ, hφ, h1, h2⟩ := hap ε hε
    have hf : ContDiff ℝ 1 fun p => b p + φ p := hb.add hφ.1
    have hgr : ∀ p, grad (fun p => b p + φ p) p = grad b p + grad φ p := by
      intro p
      have e : fderiv ℝ (fun p => b p + φ p) p = fderiv ℝ b p + fderiv ℝ φ p :=
        ((hb.differentiable one_ne_zero p).hasFDerivAt.add (hφ.1.differentiable one_ne_zero p).hasFDerivAt).fderiv
      ext i; fin_cases i <;> simp [grad, vec, e]
    have h0 := weak_smooth hη hc hs hX hZ hf u
    have mf : MemLp (fun p => b p + φ p) 2 (mu X Z) := memLp_cont hf.continuous hf.continuous.aestronglyMeasurable
    have mg : MemLp (grad fun p => b p + φ p) 2 (mu X Z) := memLp_cont (continuous_grad hf) (continuous_grad hf).aestronglyMeasurable
    have d1 : MemLp (fun p => w p - (b p + φ p)) 2 (mu X Z) := hw.sub mf
    have d2 : MemLp (fun p => G p - grad (fun p => b p + φ p) p) 2 (mu X Z) := hG.sub mg
    have h2' : eLpNorm (fun p => G p - grad (fun p => b p + φ p) p) 2 (mu X Z) ≤ ENNReal.ofReal ε := by
      simpa only [hgr] using h2
    have b1 := mean_le d1 hε h1
    have b2 := mean_le d2 hε h2'
    have e1 : ∫ x in Cy X Z, (w (cyl x) - (b (cyl x) + φ (cyl x))) * inner ℝ (gradient η x) u
        = (∫ x in Cy X Z, w (cyl x) * inner ℝ (gradient η x) u) - ∫ x in Cy X Z, (b (cyl x) + φ (cyl x)) * inner ℝ (gradient η x) u := by
      rw [← integral_sub (int_value hη hc hZ hw u) (int_value hη hc hZ mf u)]; simp only [sub_mul]
    have e2 : ∫ x in Cy X Z, η x * inner ℝ (lift (fun p => G p - grad (fun p => b p + φ p) p) x) u
        = (∫ x in Cy X Z, η x * inner ℝ (lift G x) u) - ∫ x in Cy X Z, η x * inner ℝ (lift (grad fun p => b p + φ p) x) u := by
      rw [← integral_sub (int_field hη hc hZ hG u) (int_field hη hc hZ mg u)]; simp only [lift_sub, inner_sub_left, mul_sub]
    have hDe : D = (∫ x in Cy X Z, (w (cyl x) - (b (cyl x) + φ (cyl x))) * inner ℝ (gradient η x) u)
        + ∫ x in Cy X Z, η x * inner ℝ (lift (fun p => G p - grad (fun p => b p + φ p) p) x) u := by
      rw [e1, e2, h0, hD]; ring
    have c1 : ‖∫ x in Cy X Z, (w (cyl x) - (b (cyl x) + φ (cyl x))) * inner ℝ (gradient η x) u‖ ≤ (N * ‖u‖) * (k * (ε * S)) := by
      have := finite_Cy (X := X) hZ
      have i := ((memLp_cyl hZ d1).norm).integrable (by norm_num : (1:ENNReal) ≤ 2)
      refine (norm_integral_le_of_norm_le (g := fun x => (N * ‖u‖) * ‖w (cyl x) - (b (cyl x) + φ (cyl x))‖) (i.const_mul _)
        (Eventually.of_forall fun x => ?_)).trans ?_
      · rw [norm_mul, mul_comm]
        exact mul_le_mul_of_nonneg_right ((norm_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right (hN x) (norm_nonneg _))) (norm_nonneg _)
      · rw [integral_const_mul, integral_cyl (h := fun p => ‖w p - (b p + φ p)‖) hZ d1.1.norm, smul_eq_mul]
        gcongr
    have c2 : ‖∫ x in Cy X Z, η x * inner ℝ (lift (fun p => G p - grad (fun p => b p + φ p) p) x) u‖ ≤ (M * ‖u‖) * (k * (ε * S)) := by
      have := finite_Cy (X := X) hZ
      have i := ((memLp_cyl hZ d2).norm).integrable (by norm_num : (1:ENNReal) ≤ 2)
      refine (norm_integral_le_of_norm_le (g := fun x => (M * ‖u‖) * ‖G (cyl x) - grad (fun p => b p + φ p) (cyl x)‖) (i.const_mul _)
        (Eventually.of_forall fun x => ?_)).trans ?_
      · rw [norm_mul, mul_assoc]
        refine mul_le_mul (hM x) ((norm_inner_le_norm _ _).trans ?_) (norm_nonneg _) hM0
        rw [mul_comm]
        exact mul_le_mul_of_nonneg_left (norm_lift_le _ x) (norm_nonneg _)
      · rw [integral_const_mul, integral_cyl (h := fun p => ‖G p - grad (fun p => b p + φ p) p‖) hZ d2.1.norm, smul_eq_mul]
        gcongr
    rw [hDe, ← Real.norm_eq_abs]
    refine (norm_add_le _ _).trans ((add_le_add c1 c2).trans (le_of_eq ?_))
    simp only [A]; ring
  have hD0 : |D| ≤ 0 := by
    refine le_of_forall_pos_le_add fun δ hδ => ?_
    have h := key (δ / (A + 1)) (by positivity)
    refine h.trans ?_
    rw [zero_add, mul_div_assoc', div_le_iff₀ (by positivity)]; nlinarith
  have := abs_nonpos_iff.1 hD0
  rw [hD] at this; linarith
end

theorem integrable_of_zero {F : Space → ℝ} {X Z : ℝ} (hF : IntegrableOn F (Cy X Z)) (h0 : ∀ x ∉ Cy X Z, F x = 0) : Integrable F :=
  (integrableOn_iff_integrable_of_support_subset fun x hx => by_contra fun h => hx (h0 x h)).1 hF

end GRD1.PS

open GRD1.PS in
/-- TARGET 2 for every square integrable density -/
theorem GRD1.solutionInSpaceL2 (K : SOB1.Coef) : GRD1.SolutionInSpaceL2 K := by
  intro X Z hX hZ ρ hρ b hb w G hP hE η hη hc hs
  have hs' : tsupport η ⊆ Cy X Z := hs
  obtain ⟨hw, hG, -⟩ := id hP
  have sI : ∀ F : Space → ℝ, (∀ x ∉ Cy X Z, F x = 0) → ∫ x, F x = ∫ x in Cy X Z, F x :=
    fun F h0 => (setIntegral_eq_integral_of_forall_compl_eq_zero h0).symm
  constructor
  · -- the equation
    set H : ℝ × ℝ → Ve 2 := fun p => K.Df (G p) with hH
    have mH : MemLp H 2 (mu X Z) :=
      hG.of_le_mul (K.Df_continuous.comp_aestronglyMeasurable hG.1) (Eventually.of_forall fun p => K.Df_bound (G p))
    have i1 : IntegrableOn (fun x => inner ℝ (lift H x) (gradient η x)) (Cy X Z) :=
      ((memLp_lift hZ mH).norm.integrable_mul (memLp_gradient hη hc hZ).norm).mono'
        ((memLp_lift hZ mH).1.inner (memLp_gradient hη hc hZ).1) (Eventually.of_forall fun x => norm_inner_le_norm _ _)
    have i2 : IntegrableOn (fun x => ρ (cyl x) * η x) (Cy X Z) := (memLp_cyl hZ hρ).integrable_mul (memLp_eta hη hc hZ)
    have e : (fun x => inner ℝ (lift H x) (gradient η x)) =ᵐ[volume.restrict (Cy X Z)] fun x => inner ℝ (K.Df (lift G x)) (gradient η x) := by
      filter_upwards [ae_Cy (X := X) hZ] with x hx
      rw [Df_lift K G hx.1 hx.2]
    have z1 : ∀ x ∉ Cy X Z, inner ℝ (K.Df (lift G x)) (gradient η x) = 0 := fun x hx => by rw [gradient_zero hs' hx, inner_zero_right]
    have z2 : ∀ x ∉ Cy X Z, ρ (cyl x) * η x = 0 := fun x hx => by rw [eta_zero hs' hx, mul_zero]
    refine ⟨integrable_of_zero (i1.congr e) z1, integrable_of_zero i2 z2, ?_⟩
    rw [sI _ z1, sI _ z2, ← integral_congr_ae e, pair_field hη hc hZ i1, pair_value hZ i2]
    exact hE _ (test_av hη hc hX hZ hs')
  · -- the weak gradient
    intro u
    have z1 : ∀ x ∉ Cy X Z, w (cyl x) * inner ℝ (gradient η x) u = 0 := fun x hx => by rw [gradient_zero hs' hx, inner_zero_left, mul_zero]
    have z2 : ∀ x ∉ Cy X Z, η x * inner ℝ (lift G x) u = 0 := fun x hx => by rw [eta_zero hs' hx, zero_mul]
    refine ⟨integrable_of_zero (int_value hη hc hZ hw u) z1, integrable_of_zero (int_field hη hc hZ hG u) z2, ?_⟩
    rw [sI _ z1, sI _ z2]
    exact weak_potential hη hc hZ hX hs' hb hP u

open GRD1.PS in
/-- TARGET 2 as frozen, for a continuous density -/
theorem GRD1.solutionInSpace (K : SOB1.Coef) : GRD1.SolutionInSpace K := by
  intro X Z hX hZ ρ hρ b hb w G hP hE η hη hc hs
  obtain ⟨⟨h1, -, h2⟩, h3⟩ :=
    GRD1.solutionInSpaceL2 K X Z hX hZ ρ (memLp_cont hρ hρ.aestronglyMeasurable) b hb w G hP hE η hη hc hs
  exact ⟨⟨h1, h2⟩, h3⟩

#print axioms GRD1.solutionInSpaceL2
#print axioms GRD1.solutionInSpace
