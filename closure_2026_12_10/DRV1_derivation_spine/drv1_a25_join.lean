import drv1_a25_statement
import FEX2_twins
import FEX4_Round
import FEX6_Main
import FEX6_Review

/-! DRV1 A25: proofs of the frozen statements J1, J2, J3 (`drv1_a25_statement.lean`), and T1, T2 proved false.
What is new here is small: ELV1's first variation for matter that may jump, and the change from ELV1's coordinates to Euclidean space. Existence, uniqueness and
smoothness are FEX1 to FEX6's. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace DRV1.A25
open Astra63.Gap (Space energy)
open FEX1 (Test Potential Solves)
open FEX2 (RoundLump law Isolated)
open FEX6 (Body)
open ELV1.D3 (pdi gsq flux actionU IsTestU StationaryU LB LB')

/-! ## 1. the two descriptions of space -/

/-- `pt` as a linear map that is continuous both ways -/
def ptL : (Fin 3 → ℝ) ≃L[ℝ] Space := (EuclideanSpace.equiv (Fin 3) ℝ).symm

lemma ptL_apply (x : Fin 3 → ℝ) : ptL x = pt x := rfl
lemma pt_cont : Continuous pt := ptL.continuous
lemma pt_emb : MeasurableEmbedding pt := ptL.toHomeomorph.measurableEmbedding
lemma pt_symm (y : Space) : pt (ptL.symm y) = y := ptL.apply_symm_apply y

lemma comp_pt {φ : Space → ℝ} (h : ContDiff ℝ 1 φ) : ContDiff ℝ 1 fun x => φ (pt x) := h.comp ptL.contDiff

/-- a partial derivative in ELV1's coordinates is a component of the gradient -/
lemma pdi_pt {φ : Space → ℝ} (h : ContDiff ℝ 1 φ) (i : Fin 3) (x : Fin 3 → ℝ) :
    pdi (n := 2) (fun y => φ (pt y)) i x = gradient (𝕜 := ℝ) φ (pt x) i := by
  have hd : DifferentiableAt ℝ φ (pt x) := h.differentiable one_ne_zero _
  have h1 : HasFDerivAt (fun y => φ (pt y)) ((fderiv ℝ φ (pt x)).comp (ptL : (Fin 3 → ℝ) →L[ℝ] Space)) x :=
    hd.hasFDerivAt.comp x ptL.hasFDerivAt
  have h2 : fderiv ℝ φ (pt x) (EuclideanSpace.single i (1 : ℝ)) = gradient (𝕜 := ℝ) φ (pt x) i := by
    rw [← FEX6.D.grad_inner, EuclideanSpace.inner_single_right]; simp
  unfold pdi
  rw [h1.fderiv, ← h2]
  rfl

lemma gradE_pt {φ : Space → ℝ} (h : ContDiff ℝ 1 φ) (x : Fin 3 → ℝ) :
    ELV1.D3.gradE (n := 2) (fun y => φ (pt y)) x = gradient (𝕜 := ℝ) φ (pt x) := by
  ext i; exact pdi_pt h i x

lemma Df_law {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (w : Space) :
    (law G a0 hG ha).Df w = (4 * Real.pi * G)⁻¹ • ((‖w‖ / (a0 + ‖w‖)) • w) := by
  rw [FEX1.A23.Df_eq, smul_smul, FEX2.law_d]; rfl

/-- the flux of the action, component by component, is the flux of the law's equation -/
lemma flux_pt {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {φ : Space → ℝ} (h : ContDiff ℝ 1 φ) (i : Fin 3) (x : Fin 3 → ℝ) :
    flux (n := 2) (LB' G a0) (fun y => φ (pt y)) i x = (law G a0 hG ha).Df (gradient (𝕜 := ℝ) φ (pt x)) i := by
  rw [ELV1.D3.flux_eq_Jv hG ha, gradE_pt h, Df_law hG ha]
  simp [ELV1.D3.Jv]

/-! ## 2. the first variation of the action, for matter that may jump -/

lemma matter_int {ρ : Space → ℝ} (hρ : Body ρ) {U : Set (Fin 3 → ℝ)} (hb : Bornology.IsBounded U) {k : (Fin 3 → ℝ) → ℝ} (hk : Continuous k) :
    IntegrableOn (fun x => ρ (pt x) * k x) U volume := by
  obtain ⟨m, hm⟩ := hρ.2.2
  have h1 : IntegrableOn (fun x => m * ‖k x‖) (closure U) volume := (hk.norm.const_mul m).continuousOn.integrableOn_compact hb.isCompact_closure
  refine (h1.mono_set subset_closure).mono' ((hρ.1.comp pt_cont.measurable).aestronglyMeasurable.mul hk.aestronglyMeasurable).restrict (Eventually.of_forall fun x => ?_)
  rw [norm_mul]
  exact mul_le_mul_of_nonneg_right (hm (pt x)) (norm_nonneg _)

lemma cont_int {U : Set (Fin 3 → ℝ)} (hb : Bornology.IsBounded U) {k : (Fin 3 → ℝ) → ℝ} (hk : Continuous k) : IntegrableOn k U volume :=
  (hk.continuousOn.integrableOn_compact hb.isCompact_closure).mono_set subset_closure

lemma gsq_cont {ψ : (Fin 3 → ℝ) → ℝ} (h : ContDiff ℝ 1 ψ) : Continuous (gsq (n := 2) ψ) :=
  continuous_finsetSum _ fun i _ => (ELV1.D3.continuous_pdi h i).pow 2

lemma first_variation {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : Space → ℝ} (hρ : Body ρ) (hφ : ContDiff ℝ 1 φ) {U : Set (Fin 3 → ℝ)} (hU : IsOpen U)
    (hb : Bornology.IsBounded U) {η : (Fin 3 → ℝ) → ℝ} (hη : ContDiff ℝ 1 η) :
    HasDerivAt (fun t : ℝ => actionU (n := 2) (LB G a0) (fun x => ρ (pt x)) U (fun x => φ (pt x) + t * η x))
      (∫ x in U, ((∑ i, flux (n := 2) (LB' G a0) (fun y => φ (pt y)) i x * pdi (n := 2) η i x) + ρ (pt x) * η x)) 0 := by
  have hφ' := comp_pt hφ
  have hL : Continuous (LB G a0) := continuous_iff_continuousAt.2 fun s => (ELV1.D3.LB_hasDeriv hG ha s).continuousAt
  have hL' : Continuous (LB' G a0) := ELV1.D3.LB'_continuous G a0
  have h0 := ELV1.D3.first_variationK (n := 2) (ρ := fun _ => 0) hU.measurableSet hb.isCompact_closure subset_closure (ELV1.D3.LB_hasDeriv hG ha) hL' continuousOn_const hφ' hη
  have h1 : HasDerivAt (fun t : ℝ => (∫ x in U, ρ (pt x) * φ (pt x)) + t * ∫ x in U, ρ (pt x) * η x) (∫ x in U, ρ (pt x) * η x) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).mul_const (∫ x in U, ρ (pt x) * η x)).const_add (∫ x in U, ρ (pt x) * φ (pt x))
  have h2 := h0.add h1
  have i1 := matter_int hρ hb hφ'.continuous
  have i2 := matter_int hρ hb hη.continuous
  have i3 : IntegrableOn (fun x => ∑ i, flux (n := 2) (LB' G a0) (fun y => φ (pt y)) i x * pdi (n := 2) η i x) U volume := by
    refine cont_int hb (continuous_finsetSum _ fun i _ => ?_)
    exact ((continuous_const.mul (hL'.comp (gsq_cont hφ'))).mul (ELV1.D3.continuous_pdi hφ' i)).mul (ELV1.D3.continuous_pdi hη i)
  refine (h2.congr_deriv ?_).congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)
  · simp only [zero_mul, add_zero]
    exact (integral_add i3 i2).symm
  · have i4 : IntegrableOn (fun x => LB G a0 (gsq (n := 2) (fun x => φ (pt x) + t * η x) x)) U volume :=
      cont_int hb (hL.comp (gsq_cont (ψ := fun x => φ (pt x) + t * η x) (hφ'.add (contDiff_const.mul hη))))
    change (∫ x in U, (LB G a0 (gsq (n := 2) (fun x => φ (pt x) + t * η x) x) + ρ (pt x) * (φ (pt x) + t * η x))) =
      (∫ x in U, (LB G a0 (gsq (n := 2) (fun x => φ (pt x) + t * η x) x) + 0 * (φ (pt x) + t * η x))) +
        ((∫ x in U, ρ (pt x) * φ (pt x)) + t * ∫ x in U, ρ (pt x) * η x)
    simp only [zero_mul, add_zero]
    have s1 : (∫ x in U, (ρ (pt x) * φ (pt x) + t * (ρ (pt x) * η x))) = (∫ x in U, ρ (pt x) * φ (pt x)) + t * ∫ x in U, ρ (pt x) * η x := by
      rw [integral_add i1 (i2.const_mul t), integral_const_mul]
    have s2 : (∫ x in U, (LB G a0 (gsq (n := 2) (fun x => φ (pt x) + t * η x) x) + (ρ (pt x) * φ (pt x) + t * (ρ (pt x) * η x)))) =
        (∫ x in U, LB G a0 (gsq (n := 2) (fun x => φ (pt x) + t * η x) x)) + ∫ x in U, (ρ (pt x) * φ (pt x) + t * (ρ (pt x) * η x)) :=
      integral_add i4 (i1.add (i2.const_mul t))
    rw [← s1, ← s2]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    beta_reduce
    ring

/-! ## 3. the variation is the equation -/

lemma bridge {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ ψ : Space → ℝ} (hρ : Body ρ) (hφ : ContDiff ℝ 1 φ) (hψ : ContDiff ℝ 1 ψ) (cψ : HasCompactSupport ψ)
    {U : Set (Fin 3 → ℝ)} (hs : tsupport (fun x => ψ (pt x)) ⊆ U) :
    (∫ x in U, ((∑ i, flux (n := 2) (LB' G a0) (fun y => φ (pt y)) i x * pdi (n := 2) (fun y => ψ (pt y)) i x) + ρ (pt x) * ψ (pt x))) =
      (∫ y, inner ℝ ((law G a0 hG ha).Df (gradient (𝕜 := ℝ) φ y)) (gradient (𝕜 := ℝ) ψ y)) + ∫ y, ρ y * ψ y := by
  obtain ⟨m, hm⟩ := hρ.2.2
  have i1 : Integrable (fun y => inner ℝ ((law G a0 hG ha).Df (gradient (𝕜 := ℝ) φ y)) (gradient (𝕜 := ℝ) ψ y)) volume :=
    FEX6.D.int_of (((law G a0 hG ha).Df_continuous.comp (FEX6.D.grad_cont hφ)).inner (FEX6.D.grad_cont hψ)) (FEX6.D.grad_supp cψ)
      fun y h0 => by simp only [h0, inner_zero_right]
  have i2 : Integrable (fun y => ρ y * ψ y) volume := FEX6.D.fint hρ.1 hm hψ.continuous cψ
  rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => ?_, ← integral_add i1 i2,
    ← (PiLp.volume_preserving_toLp (Fin 3)).integral_comp pt_emb]
  · refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [flux_pt hG ha hφ, pdi_pt hψ]
    change _ = inner ℝ ((law G a0 hG ha).Df (gradient (𝕜 := ℝ) φ (pt x))) (gradient (𝕜 := ℝ) ψ (pt x)) + ρ (pt x) * ψ (pt x)
    rw [PiLp.inner_apply]
    congr 1
    exact Finset.sum_congr rfl fun i _ => by simp [mul_comm]
  · have hx' : x ∉ tsupport (fun x => ψ (pt x)) := fun h => hx (hs h)
    have e : ψ (pt x) = 0 := ELV1.D3.testU_zero_off (n := 2) (η := fun x => ψ (pt x)) hx'
    simp only [ELV1.D3.pdi_zero_off (n := 2) hx', e, mul_zero, Finset.sum_const_zero, add_zero]

/-- J1 -/
theorem restIsEquation : RestIsEquation := by
  intro G a0 hG ha ρ φ hρ hφ
  obtain ⟨m, hm⟩ := hρ.2.2
  constructor
  · rintro h ψ ⟨hψ, cψ⟩
    have hψ1 : ContDiff ℝ 1 ψ := hψ.of_le (by simp)
    obtain ⟨R, hR⟩ := cψ.isCompact.isBounded.subset_ball (0 : Space)
    set U : Set (Fin 3 → ℝ) := pt ⁻¹' ball (0 : Space) R
    have hU : IsOpen U := isOpen_ball.preimage pt_cont
    have hb : Bornology.IsBounded U := by
      have : U = ptL.symm '' ball (0 : Space) R := by
        ext x; constructor
        · exact fun hx => ⟨pt x, hx, ptL.symm_apply_apply x⟩
        · rintro ⟨y, hy, rfl⟩
          have : pt (ptL.symm y) ∈ ball (0 : Space) R := by rw [pt_symm]; exact hy
          exact this
      rw [this]; exact (ptL.symm : Space →L[ℝ] (Fin 3 → ℝ)).lipschitzWith.isBounded_image isBounded_ball
    have hs : tsupport (fun x => ψ (pt x)) ⊆ U := (tsupport_comp_subset_preimage ψ pt_cont).trans (Set.preimage_mono hR)
    have cη : HasCompactSupport fun x => ψ (pt x) := cψ.comp_homeomorph ptL.toHomeomorph
    have h1 := (first_variation hG ha hρ hφ hU hb (comp_pt hψ1)).unique ((ELV1.D3.stationaryU_lit_iff (n := 2) _ U _).1 (h U hU hb) _ ⟨comp_pt hψ1, cη, hs⟩)
    rw [bridge hG ha hρ hφ hψ1 cψ hs] at h1
    exact ⟨FEX6.D.int_of (((law G a0 hG ha).Df_continuous.comp (FEX6.D.grad_cont hφ)).inner (FEX6.D.grad_cont hψ1)) (FEX6.D.grad_supp cψ)
      fun y h0 => by simp only [h0, inner_zero_right], eq_neg_of_add_eq_zero_left h1⟩
  · intro h U hU hb
    refine (ELV1.D3.stationaryU_lit_iff (n := 2) _ U _).2 fun η hη => ?_
    set ψ : Space → ℝ := fun y => η (ptL.symm y)
    have e : (fun x => ψ (pt x)) = η := funext fun x => by change η (ptL.symm (ptL x)) = η x; rw [ptL.symm_apply_apply]
    have hψ : ContDiff ℝ 1 ψ := hη.1.comp ptL.symm.contDiff
    have cψ : HasCompactSupport ψ := hη.2.1.comp_homeomorph ptL.symm.toHomeomorph
    have h1 := first_variation hG ha hρ hφ hU hb hη.1
    have h2 := bridge hG ha hρ hφ hψ cψ (U := U) (by rw [e]; exact hη.2.2)
    rw [FEX6.D.test1 hρ.1 hm (FEX6.D.grad_cont hφ) h hψ cψ, neg_add_cancel] at h2
    have e' : ∀ x, ψ (pt x) = η x := fun x => congrFun e x
    simp only [e'] at h2
    rwa [h2] at h1

/-! ## 4. one state of rest -/

lemma pot {φ : Space → ℝ} (h : ContDiff ℝ 1 φ) : Potential φ (fun x => gradient (𝕜 := ℝ) φ x) :=
  FEX6.Rev.Pushed.pot (FEX6.D.grad_cont h) fun x => by
    have := (h.differentiable one_ne_zero x).hasFDerivAt
    refine this.congr_fderiv ?_
    ext v; simp [gradient]

/-- a state of rest with nothing else pulling is a field of an isolated body in FEX2's sense -/
lemma isolated {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : Space → ℝ} (hρ : Body ρ) (hφ : ContDiff ℝ 1 φ) (h : AtRest G a0 ρ φ) (hA : Alone G a0 hG ha ρ φ) :
    Isolated (law G a0 hG ha) ρ (fun x => gradient (𝕜 := ℝ) φ x) :=
  ⟨⟨φ, pot hφ⟩, (restIsEquation G a0 hG ha ρ φ hρ hφ).1 h, hA⟩

lemma same_up_to_constant {φ ψ : Space → ℝ} (hφ : ContDiff ℝ 1 φ) (hψ : ContDiff ℝ 1 ψ) (h : ∀ x, gradient (𝕜 := ℝ) ψ x = gradient (𝕜 := ℝ) φ x) :
    ∃ c : ℝ, ∀ x, ψ x = φ x + c := by
  have d1 := hφ.differentiable one_ne_zero
  have d2 := hψ.differentiable one_ne_zero
  have hz : ∀ x, fderiv ℝ (fun y => ψ y - φ y) x = 0 := fun x => by
    rw [fderiv_fun_sub (d2 x) (d1 x), sub_eq_zero]
    exact (InnerProductSpace.toDual ℝ Space).symm.injective (h x)
  refine ⟨ψ 0 - φ 0, fun x => ?_⟩
  have := is_const_of_fderiv_eq_zero (d2.sub d1) hz x 0
  simp only [Pi.sub_apply] at this
  linarith

/-- J2 -/
theorem oneStateOfRest : OneStateOfRest := by
  intro G a0 hG ha ρ hρ h0
  obtain ⟨g, gi, -, ⟨u, hu, hug⟩, -, one⟩ := FEX6.oneFieldEveryBody_all (law G a0 hG ha) ρ hρ h0
  have e : (fun x => gradient (𝕜 := ℝ) u x) = g := funext hug
  have hi : Isolated (law G a0 hG ha) ρ (fun x => gradient (𝕜 := ℝ) u x) := by rw [e]; exact gi
  refine ⟨u, hu, (restIsEquation G a0 hG ha ρ u hρ hu).2 hi.2.1, hi.2.2, fun ψ hψ hr hA => ?_⟩
  have h1 := one _ (isolated hG ha hρ hψ hr hA) (FEX6.D.grad_cont hψ)
  exact same_up_to_constant hu hψ fun x => (congrFun h1 x).trans (hug x).symm

/-! ## 5. round matter: row S4 -/

lemma body_of_continuous {ρ : Space → ℝ} (h : Continuous ρ) (hc : HasCompactSupport ρ) : Body ρ := by
  obtain ⟨m, hm⟩ := hc.exists_bound_of_continuous h
  exact ⟨h.measurable, hc, m, fun x => hm x⟩

/-- J3 -/
theorem roundIsRowS4 : RoundIsRowS4 := by
  intro G a0 hG ha ρ φ hρ hc h0 hr hφ hR hA x hx
  obtain ⟨p, hp, -, -, -, one⟩ := FEX4.R.roundSmoothC1 (law G a0 hG ha) ρ hρ hc h0 hr
  have e : gradient (𝕜 := ℝ) φ x = p x :=
    congrFun (one _ (isolated hG ha (body_of_continuous hρ.continuous hc) hφ hR hA) (FEX6.D.grad_cont hφ)) x
  have h1 := FEX2.round_law G a0 hG ha hp x hx
  have hx' : 0 < ‖x‖ := norm_pos_iff.2 hx
  obtain ⟨k, hk, ek⟩ := hp.along x
  have hdir : p x = ‖p x‖ • (‖x‖⁻¹ • x) := by
    rw [ek, norm_smul, Real.norm_of_nonneg hk, smul_smul, mul_assoc, mul_inv_cancel₀ hx'.ne', mul_one]
  have hN : 0 ≤ G * (∫ y in ball (0 : Space) ‖x‖, ρ y) / ‖x‖ ^ 2 := by
    have : 0 ≤ ∫ y in ball (0 : Space) ‖x‖, ρ y := integral_nonneg h0
    positivity
  set gN := G * (∫ y in ball (0 : Space) ‖x‖, ρ y) / ‖x‖ ^ 2
  have hsize : ‖p x‖ = DRV1.nuB (gN / a0) * gN := by
    rcases hN.eq_or_lt with hz | hpos
    · rw [← hz] at h1 ⊢
      rw [mul_zero]
      rcases div_eq_zero_iff.1 h1 with h | h
      · exact pow_eq_zero_iff (two_ne_zero) |>.1 h
      · have := norm_nonneg (p x); linarith
    · have hpp : 0 < ‖p x‖ := by
        rcases (norm_nonneg (p x)).eq_or_lt with hz | h
        · rw [← hz] at h1; simp at h1; linarith
        · exact h
      exact (DRV1.law_iff_nu ha hpp hpos).1 h1
  rw [e, hdir, hsize]

/-! ## 6. the two altered statements are false -/

/-- T1: with the sign of the matter reversed the equation is another one -/
theorem wrongSign_false : ¬ WrongSign := by
  intro h
  let b : ContDiffBump (0 : Space) := ⟨1, 2, one_pos, one_lt_two⟩
  have hb : Body b := body_of_continuous b.continuous b.hasCompactSupport
  obtain ⟨φ, hφ, hr, -, -⟩ := oneStateOfRest 1 1 one_pos one_pos b hb fun x => b.nonneg
  have s1 := (restIsEquation 1 1 one_pos one_pos b φ hb hφ).1 hr
  have s2 := (h 1 1 one_pos one_pos b φ hb hφ).1 hr
  have e := congrFun (FEX2.field_determines _ b.continuous b.continuous.neg s1 s2 (ae_eq_refl _)) 0
  have e1 : b (0 : Space) = 1 := b.one_of_mem_closedBall (mem_closedBall_self one_pos.le)
  rw [e1] at e; norm_num [e1] at e

/-- T2: without "nothing else pulls from far away" there are many states of rest -/
theorem oneWithoutAlone_false : ¬ OneWithoutAlone := by
  intro h
  let a : Space := EuclideanSpace.single 0 (1 : ℝ)
  have hz : Body (fun _ : Space => (0 : ℝ)) := ⟨measurable_const, HasCompactSupport.zero, 0, fun _ => by simp⟩
  have c1 : ContDiff ℝ 1 fun _ : Space => (0 : ℝ) := contDiff_const
  have c2 : ContDiff ℝ 1 fun x : Space => (inner ℝ a x : ℝ) := (innerSL ℝ a).contDiff
  have g1 : (fun x : Space => gradient (𝕜 := ℝ) (fun _ : Space => (0 : ℝ)) x) = fun _ => (0 : Space) := funext fun x => by simp [gradient]
  have g2 : (fun x : Space => gradient (𝕜 := ℝ) (fun x : Space => (inner ℝ a x : ℝ)) x) = fun _ => a := funext fun x => by
    have : fderiv ℝ (fun x : Space => (inner ℝ a x : ℝ)) x = innerSL ℝ a := (innerSL ℝ a).fderiv
    apply ext_inner_right ℝ; intro v; rw [FEX6.D.grad_inner, this]; rfl
  have r1 : AtRest 1 1 (fun _ => 0) (fun _ => 0) := (restIsEquation 1 1 one_pos one_pos _ _ hz c1).2 (by rw [g1]; exact (FEX2.Twins.const_ok _ 0).2)
  have r2 : AtRest 1 1 (fun _ => 0) (fun x => inner ℝ a x) := (restIsEquation 1 1 one_pos one_pos _ _ hz c2).2 (by rw [g2]; exact (FEX2.Twins.const_ok _ a).2)
  obtain ⟨c, hc⟩ := h 1 1 one_pos one_pos (fun _ => 0) (fun _ => 0) (fun x => inner ℝ a x) hz (fun _ => le_rfl) c1 c2 r1 r2
  have e0 := hc 0
  have e1 := hc a
  simp only [inner_zero_right, zero_add] at e0 e1
  have : (inner ℝ a a : ℝ) = 1 := by simp [a]
  rw [this, ← e0] at e1
  norm_num at e1
end DRV1.A25

#print axioms DRV1.A25.restIsEquation
#print axioms DRV1.A25.oneStateOfRest
#print axioms DRV1.A25.roundIsRowS4
#print axioms DRV1.A25.wrongSign_false
#print axioms DRV1.A25.oneWithoutAlone_false
