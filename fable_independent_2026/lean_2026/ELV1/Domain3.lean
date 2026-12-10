import ELV1.Nulls3
import Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts

/-!
# ELV1.Domain3 — the variation on any bounded open set (addendum A2, residual D)

Lane ELV1, addendum A2 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A2.md). Carl's decision
(2026-12-10). Information only; kappa = 1/2 and 5.41 FITTED.

Region: any bounded open U in R^(n+1). S_U[psi] = integral over U of [ L(|grad psi|^2) + rho psi ]. Variations: eta
C^1 with compact support, tsupport eta inside U (`IsTestU`).

* `first_variationK` (D1): the first variation, for U measurable inside a compact K with rho continuous on K (for U
  bounded, K = closure U).
* `ibpU` (D2): integral over U of J . grad eta = - integral over U of eta div J, for J C^1 on an open V containing U.
  Both integrands vanish off tsupport eta, so the integrals are whole-space integrals; each coordinate is Mathlib's
  whole-space integration by parts (`integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable`). No boundary regularity
  of U and no partition of unity are needed.
* `fundamental_lemmaU` (D3), `stationaryU_iff` (D4).
* `formB_stationaryU_iff` (D5): form B on U, nulls included (with ELV1.Nulls3).
* `formB_weakU_iff`: N1 (weak form, phi only C^1) on U.
* `null_forces_vacuumU`: N4 on U.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

open DRV1

variable {n : ℕ}

/-- S_U[psi] -/
noncomputable def actionU (L : ℝ → ℝ) (ρ : (Fin (n + 1) → ℝ) → ℝ) (U : Set (Fin (n + 1) → ℝ))
    (ψ : (Fin (n + 1) → ℝ) → ℝ) : ℝ :=
  ∫ x in U, (L (gsq ψ x) + ρ x * ψ x)

/-- an admissible variation on U: C^1, compact support inside U -/
def IsTestU (U : Set (Fin (n + 1) → ℝ)) (η : (Fin (n + 1) → ℝ) → ℝ) : Prop :=
  ContDiff ℝ 1 η ∧ HasCompactSupport η ∧ tsupport η ⊆ U

/-- phi is stationary for S_U -/
def StationaryU (L : ℝ → ℝ) (ρ : (Fin (n + 1) → ℝ) → ℝ) (U : Set (Fin (n + 1) → ℝ))
    (φ : (Fin (n + 1) → ℝ) → ℝ) : Prop :=
  ∀ η, IsTestU U η → HasDerivAt (fun t => actionU L ρ U (fun x => φ x + t * η x)) 0 0

theorem testU_zero_off {η : (Fin (n + 1) → ℝ) → ℝ}
    {x : Fin (n + 1) → ℝ} (hx : x ∉ tsupport η) : η x = 0 :=
  image_eq_zero_of_notMem_tsupport hx

theorem pdi_zero_off {η : (Fin (n + 1) → ℝ) → ℝ} {x : Fin (n + 1) → ℝ} (hx : x ∉ tsupport η)
    (i : Fin (n + 1)) : pdi η i x = 0 := by
  have : fderiv ℝ η x = 0 := Function.notMem_support.1 (fun h => hx (support_fderiv_subset ℝ h))
  simp [pdi, this]

/-- a function continuous on a compact K and zero off K is integrable on the whole space -/
theorem integrable_of_zero_off {f : (Fin (n + 1) → ℝ) → ℝ} {K : Set (Fin (n + 1) → ℝ)} (hK : IsCompact K)
    (hf : ContinuousOn f K) (h0 : ∀ x, x ∉ K → f x = 0) : Integrable f :=
  (integrableOn_iff_integrable_of_support_subset (fun x hx => by
    by_contra h; exact hx (h0 x h))).1 (hf.integrableOn_compact hK)

/-- D1: THE FIRST VARIATION on a measurable U inside a compact K -/
theorem first_variationK {L L' : ℝ → ℝ} {ρ φ η : (Fin (n + 1) → ℝ) → ℝ} {U K : Set (Fin (n + 1) → ℝ)}
    (hUm : MeasurableSet U) (hK : IsCompact K) (hUK : U ⊆ K)
    (hL : ∀ s, HasDerivAt L (L' s) s) (hL' : Continuous L') (hρ : ContinuousOn ρ K)
    (hφ : ContDiff ℝ 1 φ) (hη : ContDiff ℝ 1 η) :
    HasDerivAt (fun t => actionU L ρ U (fun x => φ x + t * η x))
      (∫ x in U, ((∑ i, flux L' φ i x * pdi η i x) + ρ x * η x)) 0 := by
  have hφd := hφ.differentiable one_ne_zero
  have hηd := hη.differentiable one_ne_zero
  have hgφ := continuous_pdi hφ
  have hgη := continuous_pdi hη
  have hηc := hη.continuous
  have hφc := hφ.continuous
  have hLc : Continuous L := continuous_iff_continuousAt.2 fun s => (hL s).continuousAt
  have hfun : (fun t => actionU L ρ U (fun x => φ x + t * η x)) = fun t =>
      ∫ x in U, (L (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) + ρ x * (φ x + t * η x)) := by
    funext t; unfold actionU gsq; simp only [pdi_var hφd hηd]
  rw [hfun]
  set Q : Set (ℝ × (Fin (n + 1) → ℝ)) := Metric.closedBall (0 : ℝ) 1 ×ˢ K with hQdef
  have hQc : IsCompact Q := (isCompact_closedBall _ _).prod hK
  have h2 : MapsTo Prod.snd Q K := fun q hq => hq.2
  have hA : Continuous fun q : ℝ × (Fin (n + 1) → ℝ) =>
      L' (∑ i, (pdi φ i q.2 + q.1 * pdi η i q.2) ^ 2) *
        (∑ i, 2 * (pdi φ i q.2 + q.1 * pdi η i q.2) * pdi η i q.2) := by fun_prop
  have hF'c : ContinuousOn (fun q : ℝ × (Fin (n + 1) → ℝ) =>
      L' (∑ i, (pdi φ i q.2 + q.1 * pdi η i q.2) ^ 2) *
        (∑ i, 2 * (pdi φ i q.2 + q.1 * pdi η i q.2) * pdi η i q.2) + ρ q.2 * η q.2) Q :=
    hA.continuousOn.add ((hρ.comp continuousOn_snd h2).mul (hηc.comp continuous_snd).continuousOn)
  obtain ⟨C, hC⟩ := hQc.exists_bound_of_continuousOn hF'c
  have hFt : ∀ t : ℝ, ContinuousOn (fun x =>
      L (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) + ρ x * (φ x + t * η x)) K := fun t =>
    (by fun_prop : Continuous fun x => L (∑ i, (pdi φ i x + t * pdi η i x) ^ 2)).continuousOn.add
      (hρ.mul (by fun_prop : Continuous fun x => φ x + t * η x).continuousOn)
  have hF't : ∀ t : ℝ, ContinuousOn (fun x =>
      L' (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) *
        (∑ i, 2 * (pdi φ i x + t * pdi η i x) * pdi η i x) + ρ x * η x) K := fun t =>
    (by fun_prop : Continuous fun x => L' (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) *
        (∑ i, 2 * (pdi φ i x + t * pdi η i x) * pdi η i x)).continuousOn.add
      (hρ.mul hηc.continuousOn)
  have hfin : volume U ≠ ⊤ := ((measure_mono hUK).trans_lt hK.measure_lt_top).ne
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict U)
    (x₀ := (0 : ℝ)) (s := Metric.ball (0 : ℝ) 1) (bound := fun _ => C)
    (F := fun t x => L (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) + ρ x * (φ x + t * η x))
    (F' := fun t x => L' (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) *
        (∑ i, 2 * (pdi φ i x + t * pdi η i x) * pdi η i x) + ρ x * η x)
    (Metric.ball_mem_nhds 0 one_pos)
    (Eventually.of_forall fun t =>
      (((hFt t).integrableOn_compact hK).mono_set hUK).aestronglyMeasurable)
    (((hFt 0).integrableOn_compact hK).mono_set hUK)
    (((hF't 0).integrableOn_compact hK).mono_set hUK).aestronglyMeasurable
    ((ae_restrict_mem hUm).mono fun x hx t ht =>
      hC (t, x) ⟨Metric.ball_subset_closedBall ht, hUK hx⟩)
    (integrableOn_const hfin)
    (Eventually.of_forall fun x t _ => by
      have hs : HasDerivAt (fun t => ∑ i, (pdi φ i x + t * pdi η i x) ^ 2)
          (∑ i, 2 * (pdi φ i x + t * pdi η i x) * pdi η i x) t :=
        HasDerivAt.fun_sum (fun i _ => sq_line _ _ t)
      have h3 : HasDerivAt (fun t => φ x + t * η x) (η x) t := by
        simpa using ((hasDerivAt_id t).mul_const (η x)).const_add (φ x)
      exact ((hL _).comp t hs).add (h3.const_mul (ρ x)))
  have e : (∫ x in U, (L' (∑ i, (pdi φ i x + 0 * pdi η i x) ^ 2) *
        (∑ i, 2 * (pdi φ i x + 0 * pdi η i x) * pdi η i x) + ρ x * η x)) =
      ∫ x in U, ((∑ i, flux L' φ i x * pdi η i x) + ρ x * η x) := by
    congr 1; funext x
    simp only [zero_mul, add_zero, flux, gsq, Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl (fun i _ => ?_)
    ring
  rw [← e]
  exact key.2

/-- D2: INTEGRATION BY PARTS ON U. For J C^1 on an open V containing U and a test eta on U:
    integral over U of J . grad eta = - integral over U of eta div J -/
theorem ibpU {U V : Set (Fin (n + 1) → ℝ)} (hUV : U ⊆ V) (hV : IsOpen V)
    {η : (Fin (n + 1) → ℝ) → ℝ} (hη : IsTestU U η) {J : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ}
    (hJ : ∀ i, ContDiffOn ℝ 1 (J i) V) :
    ∫ x in U, ∑ i, J i x * pdi η i x = - ∫ x in U, η x * divV J x := by
  set K := tsupport η with hKdef
  have hK : IsCompact K := hη.2.1
  have hKV : K ⊆ V := hη.2.2.trans hUV
  have hηc := hη.1.continuous
  have hgη := continuous_pdi hη.1
  have hηd := hη.1.differentiable one_ne_zero
  have hJc : ∀ i, ContinuousOn (J i) K := fun i => (hJ i).continuousOn.mono hKV
  have hDJ : ∀ i, ContinuousOn (fun x => fderiv ℝ (J i) x (Pi.single i 1)) K := fun i =>
    (((hJ i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const).mono hKV
  have hJd : ∀ i, ∀ x ∈ K, DifferentiableAt ℝ (J i) x := fun i x hx =>
    ((hJ i).differentiableOn one_ne_zero x (hKV hx)).differentiableAt (hV.mem_nhds (hKV hx))
  have iA : ∀ i, Integrable (fun x => J i x * pdi η i x) :=
    fun i => integrable_of_zero_off hK ((hJc i).mul (hgη i).continuousOn)
      (fun x hx => by rw [pdi_zero_off hx, mul_zero])
  have iB : ∀ i, Integrable (fun x => fderiv ℝ (J i) x (Pi.single i 1) * η x) :=
    fun i => integrable_of_zero_off hK ((hDJ i).mul hηc.continuousOn)
      (fun x hx => by rw [testU_zero_off hx, mul_zero])
  have iC : ∀ i, Integrable (fun x => J i x * η x) :=
    fun i => integrable_of_zero_off hK ((hJc i).mul hηc.continuousOn)
      (fun x hx => by rw [testU_zero_off hx, mul_zero])
  have hibp : ∀ i, ∫ x, J i x * fderiv ℝ η x (Pi.single i 1) =
      - ∫ x, fderiv ℝ (J i) x (Pi.single i 1) * η x := fun i =>
    integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (iB i) (iA i) (iC i)
      (fun x hx => hJd i x hx) (fun x _ => hηd x)
  have hL : (∫ x in U, ∑ i, J i x * pdi η i x) = ∫ x, ∑ i, J i x * pdi η i x := by
    refine setIntegral_eq_integral_of_forall_compl_eq_zero (fun x hx => ?_)
    have hxK : x ∉ K := fun h => hx (hη.2.2 h)
    exact Finset.sum_eq_zero fun i _ => by rw [pdi_zero_off hxK, mul_zero]
  have hR : (∫ x in U, η x * divV J x) = ∫ x, η x * divV J x := by
    refine setIntegral_eq_integral_of_forall_compl_eq_zero (fun x hx => ?_)
    rw [testU_zero_off (fun h => hx (hη.2.2 h)), zero_mul]
  rw [hL, hR, integral_finsetSum _ (fun i _ => iA i)]
  have hdv : (fun x => η x * divV J x) = fun x => ∑ i, fderiv ℝ (J i) x (Pi.single i 1) * η x := by
    funext x; unfold divV; rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  rw [hdv, integral_finsetSum _ (fun i _ => iB i), ← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun i _ => hibp i

/-- D3: THE FUNDAMENTAL LEMMA on any open U (continuous integrand; everywhere, not only a.e.) -/
theorem fundamental_lemmaU {U : Set (Fin (n + 1) → ℝ)} (hU : IsOpen U) {f : (Fin (n + 1) → ℝ) → ℝ}
    (hf : ContinuousOn f U) (h : ∀ η, IsTestU U η → ∫ x in U, η x * f x = 0) : ∀ x ∈ U, f x = 0 := by
  have hae := hU.ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := volume)
    (hf.locallyIntegrableOn hU.measurableSet) (fun g hg hgs hgt => by
      have hT : IsTestU U g := ⟨hg.of_le (by exact_mod_cast le_top), hgs, hgt⟩
      have h0 := h g hT
      rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := U) (fun x hx => by
        rw [testU_zero_off (fun h' => hx (hgt h')), zero_smul])]
      simpa only [smul_eq_mul] using h0)
  intro x hx
  by_contra hne
  have hW : IsOpen (U ∩ f ⁻¹' {0}ᶜ) := hf.isOpen_inter_preimage hU isOpen_compl_singleton
  have hpos : 0 < volume (U ∩ f ⁻¹' {0}ᶜ) := hW.measure_pos volume ⟨x, hx, hne⟩
  have hnull : volume {y | ¬ (y ∈ U → f y = 0)} = 0 := ae_iff.1 hae
  have hsub : U ∩ f ⁻¹' {0}ᶜ ⊆ {y | ¬ (y ∈ U → f y = 0)} := fun y hy hy' => hy.2 (hy' hy.1)
  exact absurd (measure_mono_null hsub hnull) hpos.ne'

/-- D1 + D2: the first variation on U is integral over U of eta (rho - div J) -/
theorem first_variationU_EL {L L' : ℝ → ℝ} {ρ φ η : (Fin (n + 1) → ℝ) → ℝ} {U V : Set (Fin (n + 1) → ℝ)}
    (hUo : IsOpen U) (hUb : Bornology.IsBounded U) (hL : ∀ s, HasDerivAt L (L' s) s)
    (hL' : Continuous L') (hρ : ContinuousOn ρ (closure U)) (hφ : ContDiff ℝ 1 φ)
    (hV : IsOpen V) (hUV : U ⊆ V) (hJ : ∀ i, ContDiffOn ℝ 1 (flux L' φ i) V) (hη : IsTestU U η) :
    HasDerivAt (fun t => actionU L ρ U (fun x => φ x + t * η x))
      (∫ x in U, η x * (ρ x - divV (flux L' φ) x)) 0 := by
  have hK := hUb.isCompact_closure
  refine (first_variationK hUo.measurableSet hK subset_closure hL hL' hρ hφ hη.1).congr_deriv ?_
  set T := tsupport η
  have hT : IsCompact T := hη.2.1
  have hTU : T ⊆ U := hη.2.2
  have hηc := hη.1.continuous
  have hgη := continuous_pdi hη.1
  have hJc : ∀ i, ContinuousOn (flux L' φ i) T := fun i => (hJ i).continuousOn.mono (hTU.trans hUV)
  have hDJ : ContinuousOn (divV (flux L' φ)) T := by
    unfold divV
    exact continuousOn_finsetSum _ fun i _ =>
      (((hJ i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const).mono (hTU.trans hUV)
  have i1 : IntegrableOn (fun x => ∑ i, flux L' φ i x * pdi η i x) U :=
    (integrable_of_zero_off hT (continuousOn_finsetSum _ fun i _ => (hJc i).mul (hgη i).continuousOn)
      (fun x hx => by simp [pdi_zero_off hx])).integrableOn
  have i2 : IntegrableOn (fun x => ρ x * η x) U :=
    (hρ.mul hηc.continuousOn).integrableOn_compact hK |>.mono_set subset_closure
  have i3 : IntegrableOn (fun x => η x * divV (flux L' φ) x) U :=
    (integrable_of_zero_off hT (hηc.continuousOn.mul hDJ)
      (fun x hx => by simp [testU_zero_off hx])).integrableOn
  rw [integral_add i1 i2, ibpU hUV hV hη hJ]
  have : (∫ x in U, η x * (ρ x - divV (flux L' φ) x)) =
      (∫ x in U, ρ x * η x) - ∫ x in U, η x * divV (flux L' φ) x := by
    rw [← integral_sub i2 i3]; congr 1; funext x; ring
  rw [this]; ring

/-- D4: STATIONARY IFF EULER-LAGRANGE ON ANY BOUNDED OPEN U: div J = rho at every point of U -/
theorem stationaryU_iff {L L' : ℝ → ℝ} {ρ φ : (Fin (n + 1) → ℝ) → ℝ} {U V : Set (Fin (n + 1) → ℝ)}
    (hUo : IsOpen U) (hUb : Bornology.IsBounded U) (hL : ∀ s, HasDerivAt L (L' s) s)
    (hL' : Continuous L') (hρ : ContinuousOn ρ (closure U)) (hφ : ContDiff ℝ 1 φ)
    (hV : IsOpen V) (hUV : U ⊆ V) (hJ : ∀ i, ContDiffOn ℝ 1 (flux L' φ i) V) :
    StationaryU L ρ U φ ↔ ∀ x ∈ U, divV (flux L' φ) x = ρ x := by
  constructor
  · intro hst
    have hDJc : ContinuousOn (divV (flux L' φ)) V := by
      unfold divV
      exact continuousOn_finsetSum _ fun i _ =>
        ((hJ i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const
    have hfc : ContinuousOn (fun x => ρ x - divV (flux L' φ) x) U :=
      (hρ.mono subset_closure).sub (hDJc.mono hUV)
    have := fundamental_lemmaU hUo hfc (fun η hT =>
      (first_variationU_EL hUo hUb hL hL' hρ hφ hV hUV hJ hT).unique (hst η hT))
    intro x hx; have := this x hx; linarith
  · intro hEL η hT
    have h := first_variationU_EL hUo hUb hL hL' hρ hφ hV hUV hJ hT
    have h0 : (∫ x in U, η x * (ρ x - divV (flux L' φ) x)) = 0 := by
      refine setIntegral_eq_zero_of_forall_eq_zero (fun x hx => ?_)
      rw [hEL x hx, sub_self, mul_zero]
    rwa [h0] at h

/-- the literal functional (DRV1's F) and the extended one are the same functional on U -/
theorem stationaryU_lit_iff {G a0 : ℝ} (ρ : (Fin (n + 1) → ℝ) → ℝ) (U : Set (Fin (n + 1) → ℝ))
    (φ : (Fin (n + 1) → ℝ) → ℝ) :
    StationaryU (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ U φ ↔
      StationaryU (LB G a0) ρ U φ := by
  have e : ∀ ψ, actionU (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ U ψ =
      actionU (LB G a0) ρ U ψ := by
    intro ψ
    unfold actionU LB Fabs
    congr 1; funext x
    rw [abs_of_nonneg (div_nonneg (gsq_nonneg ψ x) (sq_nonneg a0))]
  unfold StationaryU
  simp only [e]

/-- D5: FORM B ON ANY BOUNDED OPEN U, NULLS INCLUDED. For phi C^2 and rho continuous on closure U: phi is
    stationary iff div( mu(|grad phi|/a0) grad phi ) = 4 pi G rho at every point of U -/
theorem formB_stationaryU_iff {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : (Fin (n + 1) → ℝ) → ℝ}
    {U : Set (Fin (n + 1) → ℝ)} (hUo : IsOpen U) (hUb : Bornology.IsBounded U)
    (hφ : ContDiff ℝ 2 φ) (hρ : ContinuousOn ρ (closure U)) :
    StationaryU (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ U φ ↔
      ∀ x ∈ U, divV (fun i y => muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) x = 4 * Real.pi * G * ρ x := by
  have hpi := Real.pi_pos
  rw [stationaryU_lit_iff, stationaryU_iff hUo hUb (LB_hasDeriv hG ha) (LB'_continuous G a0) hρ
    (hφ.of_le (by norm_num)) isOpen_univ (subset_univ _)
    (fun i => (flux_contDiff hG ha hφ i).contDiffOn)]
  simp only [divV_formB hG ha hφ]
  constructor
  · intro h x hx
    have := h x hx
    field_simp at this
    linarith
  · intro h x hx
    rw [h x hx]
    field_simp

/-- N1 on U: THE WEAK FORM ACROSS NULLS on any bounded open U, phi only C^1 -/
theorem formB_weakU_iff {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : (Fin (n + 1) → ℝ) → ℝ}
    {U : Set (Fin (n + 1) → ℝ)} (hUo : IsOpen U) (hUb : Bornology.IsBounded U)
    (hφ : ContDiff ℝ 1 φ) (hρ : ContinuousOn ρ (closure U)) :
    StationaryU (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ U φ ↔
      ∀ η, IsTestU U η → ∫ x in U, ((∑ i, 1 / (4 * Real.pi * G) *
        (muB (Real.sqrt (gsq φ x) / a0) * pdi φ i x) * pdi η i x) + ρ x * η x) = 0 := by
  rw [stationaryU_lit_iff]
  have hfv : ∀ η, IsTestU U η → HasDerivAt (fun t => actionU (LB G a0) ρ U (fun x => φ x + t * η x))
      (∫ x in U, ((∑ i, 1 / (4 * Real.pi * G) *
        (muB (Real.sqrt (gsq φ x) / a0) * pdi φ i x) * pdi η i x) + ρ x * η x)) 0 := by
    intro η hT
    have h := first_variationK hUo.measurableSet hUb.isCompact_closure subset_closure
      (LB_hasDeriv hG ha) (LB'_continuous G a0) hρ hφ hT.1
    simp only [flux_eq_Jv hG ha, ← muB_flux_eq ha] at h
    exact h
  constructor
  · intro h η hT
    exact (hfv η hT).unique (h η hT)
  · intro h η hT
    have := hfv η hT
    rwa [h η hT] at this

/-- N4 on U: a C^2 stationary phi with grad phi(x) = 0 at a point x of U has rho(x) = 0 -/
theorem null_forces_vacuumU {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : (Fin (n + 1) → ℝ) → ℝ}
    {U : Set (Fin (n + 1) → ℝ)} (hUo : IsOpen U) (hUb : Bornology.IsBounded U)
    (hφ : ContDiff ℝ 2 φ) (hρ : ContinuousOn ρ (closure U))
    (hst : StationaryU (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ U φ)
    {x : Fin (n + 1) → ℝ} (hx : x ∈ U) (hnull : gsq φ x = 0) : ρ x = 0 := by
  have hpi := Real.pi_pos
  have h := (formB_stationaryU_iff hG ha hUo hUb hφ hρ).1 hst x hx
  have hd : divV (flux (LB' G a0) φ) x = 0 := by
    unfold divV
    simp [fderiv_flux_null hG ha hφ hnull]
  rw [divV_formB hG ha hφ] at hd
  have : divV (fun i y => muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) x = 0 := by
    have h4 : (0 : ℝ) < 1 / (4 * Real.pi * G) := by positivity
    rcases mul_eq_zero.1 hd with h' | h'
    · exact absurd h' h4.ne'
    · exact h'
  rw [this] at h
  have : (0 : ℝ) < 4 * Real.pi * G := by positivity
  nlinarith [h]

end ELV1.D3
