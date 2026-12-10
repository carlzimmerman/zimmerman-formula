import Mathlib.MeasureTheory.Integral.DivergenceTheorem
import Mathlib.Analysis.Distribution.AEEqOfIntegralContDiff
import Mathlib.Analysis.Calculus.ParametricIntegral

/-!
# ELV1.Variation3 — the calculus of variations on a box in R^(n+1) (addendum A1, generic part)

Lane ELV1, addendum A1 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A1.md). Carl's decision
(2026-12-10). Information only; kappa = 1/2 and 5.41 FITTED.

Space: R^(n+1) = `Fin (n + 1) → ℝ`. Box U = Icc a b, interior O = `openBox a b`. Partial derivatives
d_i f x = fderiv f x (e_i) (`pdi`), |grad f|^2 = sum_i (d_i f)^2 (`gsq`), divergence of a field V:
sum_i fderiv (V i) x (e_i) (`divV`).

For S[psi] = integral over U of [ L(|grad psi|^2) + rho psi ]:
* `first_variation3` (A1a): d/dt S[phi + t eta] at 0 = integral over U of (J . grad eta + rho eta),
  J_i = 2 L'(|grad phi|^2) d_i phi (`flux`). Differentiation under the integral sign, with the bound taken from
  compactness of [-1, 1] x U.
* `div_step` (A1b): if J is C^1 on an open set containing U and eta is a test function (C^1, compact support inside
  O), integral of J . grad eta = - integral of eta div J. This is Mathlib's divergence theorem on boxes
  (`integral_divergence_of_hasFDerivAt_off_countable'`) applied to eta J, whose face terms vanish.
* `fundamental_lemma3` (A1c): f continuous on O with integral of eta f = 0 for every test eta is zero on O. This
  uses Mathlib's `IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero`, upgraded from a.e. to everywhere by
  continuity.
* `stationary3_iff` (A1d): phi is stationary iff div J = rho at every point of O.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

variable {n : ℕ}

/-- the partial derivative d_i f at x -/
noncomputable def pdi (f : (Fin (n + 1) → ℝ) → ℝ) (i : Fin (n + 1)) (x : Fin (n + 1) → ℝ) : ℝ :=
  fderiv ℝ f x (Pi.single i 1)

/-- |grad f|^2 -/
noncomputable def gsq (f : (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) : ℝ := ∑ i, pdi f i x ^ 2

/-- the divergence of a vector field -/
noncomputable def divV (V : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) : ℝ :=
  ∑ i, fderiv ℝ (V i) x (Pi.single i 1)

/-- the open box -/
def openBox (a b : Fin (n + 1) → ℝ) : Set (Fin (n + 1) → ℝ) := Set.pi univ fun i => Ioo (a i) (b i)

/-- S[psi] = integral over the box of L(|grad psi|^2) + rho psi -/
noncomputable def action3 (L : ℝ → ℝ) (ρ : (Fin (n + 1) → ℝ) → ℝ) (a b : Fin (n + 1) → ℝ)
    (ψ : (Fin (n + 1) → ℝ) → ℝ) : ℝ :=
  ∫ x in Icc a b, (L (gsq ψ x) + ρ x * ψ x)

/-- an admissible variation: C^1, compact support inside the open box -/
def IsTest3 (a b : Fin (n + 1) → ℝ) (η : (Fin (n + 1) → ℝ) → ℝ) : Prop :=
  ContDiff ℝ 1 η ∧ HasCompactSupport η ∧ tsupport η ⊆ openBox a b

/-- phi is stationary for S on the box -/
def Stationary3 (L : ℝ → ℝ) (ρ : (Fin (n + 1) → ℝ) → ℝ) (a b : Fin (n + 1) → ℝ)
    (φ : (Fin (n + 1) → ℝ) → ℝ) : Prop :=
  ∀ η, IsTest3 a b η → HasDerivAt (fun t => action3 L ρ a b (fun x => φ x + t * η x)) 0 0

/-- the flux J_i = 2 L'(|grad phi|^2) d_i phi -/
noncomputable def flux (L' : ℝ → ℝ) (φ : (Fin (n + 1) → ℝ) → ℝ) (i : Fin (n + 1))
    (x : Fin (n + 1) → ℝ) : ℝ :=
  2 * L' (gsq φ x) * pdi φ i x

theorem isOpen_openBox (a b : Fin (n + 1) → ℝ) : IsOpen (openBox a b) :=
  isOpen_set_pi finite_univ (fun i _ => isOpen_Ioo)

theorem openBox_subset (a b : Fin (n + 1) → ℝ) : openBox a b ⊆ Icc a b := fun x hx =>
  ⟨fun i => (hx i trivial).1.le, fun i => (hx i trivial).2.le⟩

theorem test_zero_off {a b : Fin (n + 1) → ℝ} {η : (Fin (n + 1) → ℝ) → ℝ} (hη : IsTest3 a b η)
    {x : Fin (n + 1) → ℝ} (hx : x ∉ openBox a b) : η x = 0 :=
  image_eq_zero_of_notMem_tsupport (fun h => hx (hη.2.2 h))

theorem pdi_var {φ η : (Fin (n + 1) → ℝ) → ℝ} (hφ : Differentiable ℝ φ) (hη : Differentiable ℝ η)
    (t : ℝ) (i : Fin (n + 1)) (x : Fin (n + 1) → ℝ) :
    pdi (fun x => φ x + t * η x) i x = pdi φ i x + t * pdi η i x := by
  unfold pdi
  have h : HasFDerivAt (fun x => φ x + t * η x) (fderiv ℝ φ x + t • fderiv ℝ η x) x :=
    (hφ x).hasFDerivAt.add ((hη x).hasFDerivAt.const_mul t)
  rw [h.fderiv]
  simp

theorem continuous_pdi {f : (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 1 f) (i : Fin (n + 1)) :
    Continuous (pdi f i) :=
  (hf.continuous_fderiv one_ne_zero).clm_apply continuous_const

theorem sq_line (A B t : ℝ) :
    HasDerivAt (fun t => (A + t * B) ^ 2) (2 * (A + t * B) * B) t := by
  have h1 : HasDerivAt (fun t => A + t * B) B t := by
    simpa using ((hasDerivAt_id t).mul_const B).const_add A
  exact ((h1.mul h1).congr_deriv (by ring)).congr_of_eventuallyEq
    (Eventually.of_forall fun s => (by ring : (A + s * B) ^ 2 = (A + s * B) * (A + s * B)))

/-- A1a: THE FIRST VARIATION on a box -/
theorem first_variation3 {L L' : ℝ → ℝ} {ρ φ η : (Fin (n + 1) → ℝ) → ℝ} {a b : Fin (n + 1) → ℝ}
    (hL : ∀ s, HasDerivAt L (L' s) s) (hL' : Continuous L') (hρ : ContinuousOn ρ (Icc a b))
    (hφ : ContDiff ℝ 1 φ) (hη : ContDiff ℝ 1 η) :
    HasDerivAt (fun t => action3 L ρ a b (fun x => φ x + t * η x))
      (∫ x in Icc a b, ((∑ i, flux L' φ i x * pdi η i x) + ρ x * η x)) 0 := by
  have hφd := hφ.differentiable one_ne_zero
  have hηd := hη.differentiable one_ne_zero
  have hgφ := continuous_pdi hφ
  have hgη := continuous_pdi hη
  have hηc := hη.continuous
  have hφc := hφ.continuous
  have hLc : Continuous L := continuous_iff_continuousAt.2 fun s => (hL s).continuousAt
  have hfun : (fun t => action3 L ρ a b (fun x => φ x + t * η x)) = fun t =>
      ∫ x in Icc a b, (L (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) + ρ x * (φ x + t * η x)) := by
    funext t; unfold action3 gsq; simp only [pdi_var hφd hηd]
  rw [hfun]
  set K : Set (ℝ × (Fin (n + 1) → ℝ)) := Metric.closedBall (0 : ℝ) 1 ×ˢ Icc a b with hKdef
  have hKc : IsCompact K := (isCompact_closedBall _ _).prod isCompact_Icc
  have h2 : MapsTo Prod.snd K (Icc a b) := fun q hq => hq.2
  have hA : Continuous fun q : ℝ × (Fin (n + 1) → ℝ) =>
      L' (∑ i, (pdi φ i q.2 + q.1 * pdi η i q.2) ^ 2) *
        (∑ i, 2 * (pdi φ i q.2 + q.1 * pdi η i q.2) * pdi η i q.2) := by fun_prop
  have hF'c : ContinuousOn (fun q : ℝ × (Fin (n + 1) → ℝ) =>
      L' (∑ i, (pdi φ i q.2 + q.1 * pdi η i q.2) ^ 2) *
        (∑ i, 2 * (pdi φ i q.2 + q.1 * pdi η i q.2) * pdi η i q.2) + ρ q.2 * η q.2) K :=
    hA.continuousOn.add ((hρ.comp continuousOn_snd h2).mul (hηc.comp continuous_snd).continuousOn)
  obtain ⟨C, hC⟩ := hKc.exists_bound_of_continuousOn hF'c
  have hFt : ∀ t : ℝ, ContinuousOn (fun x =>
      L (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) + ρ x * (φ x + t * η x)) (Icc a b) := fun t =>
    (by fun_prop : Continuous fun x => L (∑ i, (pdi φ i x + t * pdi η i x) ^ 2)).continuousOn.add
      (hρ.mul (by fun_prop : Continuous fun x => φ x + t * η x).continuousOn)
  have hF't : ∀ t : ℝ, ContinuousOn (fun x =>
      L' (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) *
        (∑ i, 2 * (pdi φ i x + t * pdi η i x) * pdi η i x) + ρ x * η x) (Icc a b) := fun t =>
    (by fun_prop : Continuous fun x => L' (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) *
        (∑ i, 2 * (pdi φ i x + t * pdi η i x) * pdi η i x)).continuousOn.add
      (hρ.mul hηc.continuousOn)
  have hfin : volume (Icc a b) ≠ ⊤ := (isCompact_Icc.measure_lt_top).ne
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict (Icc a b))
    (x₀ := (0 : ℝ)) (s := Metric.ball (0 : ℝ) 1) (bound := fun _ => C)
    (F := fun t x => L (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) + ρ x * (φ x + t * η x))
    (F' := fun t x => L' (∑ i, (pdi φ i x + t * pdi η i x) ^ 2) *
        (∑ i, 2 * (pdi φ i x + t * pdi η i x) * pdi η i x) + ρ x * η x)
    (Metric.ball_mem_nhds 0 one_pos)
    (Eventually.of_forall fun t => ((hFt t).integrableOn_compact isCompact_Icc).aestronglyMeasurable)
    ((hFt 0).integrableOn_compact isCompact_Icc)
    ((hF't 0).integrableOn_compact isCompact_Icc).aestronglyMeasurable
    ((ae_restrict_mem measurableSet_Icc).mono fun x hx t ht =>
      hC (t, x) ⟨Metric.ball_subset_closedBall ht, hx⟩)
    (integrableOn_const hfin)
    (Eventually.of_forall fun x t _ => by
      have hs : HasDerivAt (fun t => ∑ i, (pdi φ i x + t * pdi η i x) ^ 2)
          (∑ i, 2 * (pdi φ i x + t * pdi η i x) * pdi η i x) t :=
        HasDerivAt.fun_sum (fun i _ => sq_line _ _ t)
      have h3 : HasDerivAt (fun t => φ x + t * η x) (η x) t := by
        simpa using ((hasDerivAt_id t).mul_const (η x)).const_add (φ x)
      exact ((hL _).comp t hs).add (h3.const_mul (ρ x)))
  have e : (∫ x in Icc a b, (L' (∑ i, (pdi φ i x + 0 * pdi η i x) ^ 2) *
        (∑ i, 2 * (pdi φ i x + 0 * pdi η i x) * pdi η i x) + ρ x * η x)) =
      ∫ x in Icc a b, ((∑ i, flux L' φ i x * pdi η i x) + ρ x * η x) := by
    congr 1; funext x
    simp only [zero_mul, add_zero, flux, gsq, Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl (fun i _ => ?_)
    ring
  rw [← e]
  exact key.2

/-- A1b: THE DIVERGENCE STEP. For a flux J that is C^1 on an open set containing the box, and a test eta,
    integral of J . grad eta = - integral of eta div J (Mathlib's divergence theorem on boxes) -/
theorem div_step {a b : Fin (n + 1) → ℝ} (hab : a ≤ b) {η : (Fin (n + 1) → ℝ) → ℝ}
    (hη : IsTest3 a b η) {J : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ} {V : Set (Fin (n + 1) → ℝ)}
    (hV : IsOpen V) (hUV : Icc a b ⊆ V) (hJ : ∀ i, ContDiffOn ℝ 1 (J i) V) :
    ∫ x in Icc a b, ∑ i, J i x * pdi η i x = - ∫ x in Icc a b, η x * divV J x := by
  have hηd := hη.1.differentiable one_ne_zero
  have hηc := hη.1.continuous
  have hgη := continuous_pdi hη.1
  have hJd : ∀ i, ∀ x ∈ V, HasFDerivAt (J i) (fderiv ℝ (J i) x) x := fun i x hx =>
    (((hJ i).differentiableOn one_ne_zero x hx).differentiableAt (hV.mem_nhds hx)).hasFDerivAt
  have hJc : ∀ i, ContinuousOn (J i) (Icc a b) := fun i => ((hJ i).continuousOn).mono hUV
  have hDJc : ∀ i, ContinuousOn (fun x => fderiv ℝ (J i) x (Pi.single i 1)) (Icc a b) := fun i =>
    (((hJ i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const).mono hUV
  have hint : ContinuousOn (fun x => ∑ i, ((η x • fderiv ℝ (J i) x + J i x • fderiv ℝ η x)
      (Pi.single i 1))) (Icc a b) := by
    simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, smul_eq_mul]
    exact continuousOn_finsetSum _ fun i _ =>
      (hηc.continuousOn.mul (hDJc i)).add ((hJc i).mul (hgη i).continuousOn)
  have hdiv := integral_divergence_of_hasFDerivAt_off_countable' a b hab
    (fun i x => η x * J i x) (fun i x => η x • fderiv ℝ (J i) x + J i x • fderiv ℝ η x) ∅
    countable_empty (fun i => hηc.continuousOn.mul (hJc i))
    (fun x hx i => (hηd x).hasFDerivAt.mul (hJd i x (hUV (openBox_subset a b hx.1))))
    (hint.integrableOn_compact isCompact_Icc)
  have hface : ∀ (i : Fin (n + 1)) (c : ℝ), (c = a i ∨ c = b i) → ∀ y : Fin n → ℝ,
      η (Fin.insertNth i c y) * J i (Fin.insertNth i c y) = 0 := by
    intro i c hc y
    rw [test_zero_off hη, zero_mul]
    intro hmem
    have := hmem i trivial
    rw [Fin.insertNth_apply_same] at this
    rcases hc with rfl | rfl
    · exact lt_irrefl _ this.1
    · exact lt_irrefl _ this.2
  have hR : (∑ i : Fin (n + 1), ((∫ x in Icc (a ∘ Fin.succAbove i) (b ∘ Fin.succAbove i),
      η (Fin.insertNth i (b i) x) * J i (Fin.insertNth i (b i) x)) -
      ∫ x in Icc (a ∘ Fin.succAbove i) (b ∘ Fin.succAbove i),
      η (Fin.insertNth i (a i) x) * J i (Fin.insertNth i (a i) x))) = 0 := by
    refine Finset.sum_eq_zero (fun i _ => ?_)
    simp only [hface i (b i) (Or.inr rfl), hface i (a i) (Or.inl rfl), integral_zero, sub_self]
  rw [hR] at hdiv
  have hpt : ∀ x, (∑ i, ((η x • fderiv ℝ (J i) x + J i x • fderiv ℝ η x) (Pi.single i 1))) =
      η x * divV J x + ∑ i, J i x * pdi η i x := by
    intro x
    simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, smul_eq_mul, divV,
      pdi, Finset.sum_add_distrib, Finset.mul_sum]
  simp only [hpt] at hdiv
  have i1 : IntegrableOn (fun x => η x * divV J x) (Icc a b) := by
    refine ContinuousOn.integrableOn_compact isCompact_Icc ?_
    unfold divV
    exact hηc.continuousOn.mul (continuousOn_finsetSum _ fun i _ => hDJc i)
  have i2 : IntegrableOn (fun x => ∑ i, J i x * pdi η i x) (Icc a b) :=
    ContinuousOn.integrableOn_compact isCompact_Icc
      (continuousOn_finsetSum _ fun i _ => (hJc i).mul (hgη i).continuousOn)
  rw [integral_add i1 i2] at hdiv
  linarith

/-- A1c: THE FUNDAMENTAL LEMMA on the open box (continuous integrand; everywhere, not only a.e.) -/
theorem fundamental_lemma3 {a b : Fin (n + 1) → ℝ} {f : (Fin (n + 1) → ℝ) → ℝ}
    (hf : ContinuousOn f (openBox a b))
    (h : ∀ η, IsTest3 a b η → ∫ x in Icc a b, η x * f x = 0) : ∀ x ∈ openBox a b, f x = 0 := by
  have hO := isOpen_openBox a b
  have hae := hO.ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := volume)
    (hf.locallyIntegrableOn hO.measurableSet) (fun g hg hgs hgt => by
      have hT : IsTest3 a b g := ⟨hg.of_le (by exact_mod_cast le_top), hgs, hgt⟩
      have h0 := h g hT
      rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := Icc a b) (fun x hx => by
        rw [test_zero_off hT (fun h' => hx (openBox_subset a b h')), zero_smul])]
      simpa only [smul_eq_mul] using h0)
  intro x hx
  by_contra hne
  have hW : IsOpen (openBox a b ∩ f ⁻¹' {0}ᶜ) := hf.isOpen_inter_preimage hO isOpen_compl_singleton
  have hpos : 0 < volume (openBox a b ∩ f ⁻¹' {0}ᶜ) := hW.measure_pos volume ⟨x, hx, hne⟩
  have hnull : volume {y | ¬ (y ∈ openBox a b → f y = 0)} = 0 := ae_iff.1 hae
  have hsub : openBox a b ∩ f ⁻¹' {0}ᶜ ⊆ {y | ¬ (y ∈ openBox a b → f y = 0)} :=
    fun y hy hy' => hy.2 (hy' hy.1)
  exact absurd (measure_mono_null hsub hnull) hpos.ne'

/-- A1b+A1a: the first variation is integral of eta (rho - div J) -/
theorem first_variation3_EL {L L' : ℝ → ℝ} {ρ φ η : (Fin (n + 1) → ℝ) → ℝ} {a b : Fin (n + 1) → ℝ}
    (hab : a ≤ b) (hL : ∀ s, HasDerivAt L (L' s) s) (hL' : Continuous L')
    (hρ : ContinuousOn ρ (Icc a b)) (hφ : ContDiff ℝ 1 φ) {V : Set (Fin (n + 1) → ℝ)}
    (hV : IsOpen V) (hUV : Icc a b ⊆ V) (hJ : ∀ i, ContDiffOn ℝ 1 (flux L' φ i) V)
    (hη : IsTest3 a b η) :
    HasDerivAt (fun t => action3 L ρ a b (fun x => φ x + t * η x))
      (∫ x in Icc a b, η x * (ρ x - divV (flux L' φ) x)) 0 := by
  refine (first_variation3 hL hL' hρ hφ hη.1).congr_deriv ?_
  have hηc := hη.1.continuous
  have hgη := continuous_pdi hη.1
  have hJc : ∀ i, ContinuousOn (flux L' φ i) (Icc a b) := fun i => ((hJ i).continuousOn).mono hUV
  have i1 : IntegrableOn (fun x => ∑ i, flux L' φ i x * pdi η i x) (Icc a b) :=
    ContinuousOn.integrableOn_compact isCompact_Icc
      (continuousOn_finsetSum _ fun i _ => (hJc i).mul (hgη i).continuousOn)
  have i2 : IntegrableOn (fun x => ρ x * η x) (Icc a b) :=
    ContinuousOn.integrableOn_compact isCompact_Icc (hρ.mul hηc.continuousOn)
  have hDJc : ContinuousOn (divV (flux L' φ)) (Icc a b) := by
    unfold divV
    exact continuousOn_finsetSum _ fun i _ =>
      (((hJ i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const).mono hUV
  have i3 : IntegrableOn (fun x => η x * divV (flux L' φ) x) (Icc a b) :=
    ContinuousOn.integrableOn_compact isCompact_Icc (hηc.continuousOn.mul hDJc)
  rw [integral_add i1 i2, div_step hab hη hV hUV hJ]
  have : (∫ x in Icc a b, η x * (ρ x - divV (flux L' φ) x)) =
      (∫ x in Icc a b, ρ x * η x) - ∫ x in Icc a b, η x * divV (flux L' φ) x := by
    rw [← integral_sub i2 i3]; congr 1; funext x; ring
  rw [this]; ring

/-- A1d: STATIONARY IFF EULER-LAGRANGE ON THE BOX: div J = rho at every point of the open box -/
theorem stationary3_iff {L L' : ℝ → ℝ} {ρ φ : (Fin (n + 1) → ℝ) → ℝ} {a b : Fin (n + 1) → ℝ}
    (hab : a ≤ b) (hL : ∀ s, HasDerivAt L (L' s) s) (hL' : Continuous L')
    (hρ : ContinuousOn ρ (Icc a b)) (hφ : ContDiff ℝ 1 φ) {V : Set (Fin (n + 1) → ℝ)}
    (hV : IsOpen V) (hUV : Icc a b ⊆ V) (hJ : ∀ i, ContDiffOn ℝ 1 (flux L' φ i) V) :
    Stationary3 L ρ a b φ ↔ ∀ x ∈ openBox a b, divV (flux L' φ) x = ρ x := by
  constructor
  · intro hst
    have hDJc : ContinuousOn (divV (flux L' φ)) V := by
      unfold divV
      exact continuousOn_finsetSum _ fun i _ =>
        ((hJ i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const
    have hfc : ContinuousOn (fun x => ρ x - divV (flux L' φ) x) (openBox a b) :=
      (hρ.mono (openBox_subset a b)).sub (hDJc.mono ((openBox_subset a b).trans hUV))
    have := fundamental_lemma3 hfc (fun η hT =>
      (first_variation3_EL hab hL hL' hρ hφ hV hUV hJ hT).unique (hst η hT))
    intro x hx; have := this x hx; linarith
  · intro hEL η hT
    have h := first_variation3_EL hab hL hL' hρ hφ hV hUV hJ hT
    have h0 : (∫ x in Icc a b, η x * (ρ x - divV (flux L' φ) x)) = 0 := by
      refine setIntegral_eq_zero_of_forall_eq_zero (fun x _ => ?_)
      by_cases hx : x ∈ openBox a b
      · rw [hEL x hx, sub_self, mul_zero]
      · rw [test_zero_off hT hx, zero_mul]
    rwa [h0] at h

end ELV1.D3
