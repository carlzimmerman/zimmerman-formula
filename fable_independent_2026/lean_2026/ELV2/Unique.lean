import ELV2.Monotone
import Mathlib.MeasureTheory.Integral.DivergenceTheorem
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.MeasureTheory.Measure.OpenPos

/-!
# ELV2.Unique — uniqueness of the 3-D field equation on a box (targets B2-B4)

Lane ELV2 (closure_2026_12_10/ELV2_3d_uniqueness/FROZEN_CRITERIA.md). Carl's decision (2026-12-10). Information
only; kappa = 1/2, 5.41 and L* FITTED.

Space R^(n+1) = `Fin (n + 1) → ℝ`; box U = Icc a b, open box O (`openBox`), boundary U \ O. Partial derivative
d_i f x = fderiv f x (e_i) (`pdi`); gradient `grad`; divergence of a field V: sum_i fderiv (V i) x (e_i) (`divV`).

Dirichlet test class (`IsDirTest`): eta C^1 on R^(n+1), eta = 0 on U \ O. Weak solution (`IsWeakSol J sigma`):
integral over U of J(grad phi) . grad eta = - integral over U of sigma eta for every Dirichlet test eta.

* `weak_unique` (B2): J continuous and strictly monotone; two C^1 weak solutions with the same source that agree on
  U \ O agree on U (the monotone-operator argument).
* `strong_is_weak_on`, `strong_is_weak` (B3): if each component of J(grad phi) is C^1 (on an open set containing U) and div J(grad phi) = sigma on O, then phi is a
  weak solution (Mathlib's divergence theorem on boxes; face terms vanish because eta = 0 on U \ O).
* `strong_unique` (B3'): two such strong solutions with equal boundary values agree on U.
* `formB_strong_unique`, `formB_weak_unique` (B4): the AQUAL / form B equation
  div(mu(|grad phi|/a0) grad phi) = 4 pi G rho with Dirichlet data has at most one C^1 solution on the box.
* `poisson_unique`: the linear Poisson problem (Newtonian potential; QUMOND's second step) likewise.
* `no_bc_not_unique` (MUTATE M2, library side): without the boundary condition uniqueness fails
  (rho = 0; phi1 = 0 and phi2 = x_0 both solve form B's equation on the unit box).
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV2

variable {n : ℕ}

/-- the partial derivative d_i f at x -/
noncomputable def pdi (f : (Fin (n + 1) → ℝ) → ℝ) (i : Fin (n + 1)) (x : Fin (n + 1) → ℝ) : ℝ :=
  fderiv ℝ f x (Pi.single i 1)

/-- the gradient -/
noncomputable def grad (f : (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) : Fin (n + 1) → ℝ :=
  fun i => pdi f i x

/-- the divergence of a vector field given by components -/
noncomputable def divV (V : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) : ℝ :=
  ∑ i, fderiv ℝ (V i) x (Pi.single i 1)

/-- the open box -/
def openBox (a b : Fin (n + 1) → ℝ) : Set (Fin (n + 1) → ℝ) := Set.pi univ fun i => Ioo (a i) (b i)

/-- Dirichlet test functions: C^1, zero on the boundary of the box -/
def IsDirTest (a b : Fin (n + 1) → ℝ) (η : (Fin (n + 1) → ℝ) → ℝ) : Prop :=
  ContDiff ℝ 1 η ∧ ∀ x ∈ Icc a b, x ∉ openBox a b → η x = 0

/-- weak solution of div J(grad phi) = sigma on the box, Dirichlet test class -/
def IsWeakSol (J : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)) (σ : (Fin (n + 1) → ℝ) → ℝ)
    (a b : Fin (n + 1) → ℝ) (φ : (Fin (n + 1) → ℝ) → ℝ) : Prop :=
  ∀ η, IsDirTest a b η → ∫ x in Icc a b, dot (J (grad φ x)) (grad η x) = - ∫ x in Icc a b, σ x * η x

theorem isOpen_openBox (a b : Fin (n + 1) → ℝ) : IsOpen (openBox a b) :=
  isOpen_set_pi finite_univ (fun i _ => isOpen_Ioo)

theorem openBox_subset (a b : Fin (n + 1) → ℝ) : openBox a b ⊆ Icc a b := fun x hx =>
  ⟨fun i => (hx i trivial).1.le, fun i => (hx i trivial).2.le⟩

theorem continuous_pdi {f : (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 1 f) (i : Fin (n + 1)) :
    Continuous (pdi f i) :=
  (hf.continuous_fderiv one_ne_zero).clm_apply continuous_const

theorem continuous_grad {f : (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 1 f) : Continuous (grad f) :=
  continuous_pi fun i => continuous_pdi hf i

theorem grad_sub {f g : (Fin (n + 1) → ℝ) → ℝ} (hf : Differentiable ℝ f) (hg : Differentiable ℝ g)
    (x : Fin (n + 1) → ℝ) : grad (fun y => f y - g y) x = grad f x - grad g x := by
  have h : fderiv ℝ (fun y => f y - g y) x = fderiv ℝ f x - fderiv ℝ g x :=
    ((hf x).hasFDerivAt.sub (hg x).hasFDerivAt).fderiv
  funext i
  simp only [grad, pdi, Pi.sub_apply, h]
  rfl

/-- a linear functional on R^(n+1) vanishing on the basis vanishes -/
theorem clm_eq_zero (L : (Fin (n + 1) → ℝ) →L[ℝ] ℝ) (h : ∀ i, L (Pi.single i 1) = 0)
    (v : Fin (n + 1) → ℝ) : L v = 0 := by
  have e := LinearMap.pi_apply_eq_sum_univ (L : (Fin (n + 1) → ℝ) →ₗ[ℝ] ℝ) v
  have hs : ∀ i, (fun j : Fin (n + 1) => if i = j then (1 : ℝ) else 0) = Pi.single i 1 := by
    intro i; funext j; simp [Pi.single_apply, eq_comm]
  simp only [ContinuousLinearMap.coe_coe, hs, h, smul_zero, Finset.sum_const_zero] at e
  exact e

/-- B2: WEAK UNIQUENESS (Dirichlet) for any continuous, strictly monotone flux -/
theorem weak_unique {J : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)} {σ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} {φ₁ φ₂ : (Fin (n + 1) → ℝ) → ℝ} (hab : a ≤ b)
    (hJ : StrictMonoFlux J) (hJc : Continuous J) (h1 : ContDiff ℝ 1 φ₁) (h2 : ContDiff ℝ 1 φ₂)
    (hw1 : IsWeakSol J σ a b φ₁) (hw2 : IsWeakSol J σ a b φ₂)
    (hbd : ∀ x ∈ Icc a b, x ∉ openBox a b → φ₁ x = φ₂ x) :
    ∀ x ∈ Icc a b, φ₁ x = φ₂ x := by
  set ψ : (Fin (n + 1) → ℝ) → ℝ := fun x => φ₁ x - φ₂ x with hψdef
  have hψ : ContDiff ℝ 1 ψ := h1.sub h2
  have hT : IsDirTest a b ψ := ⟨hψ, fun x hx hx' => sub_eq_zero.2 (hbd x hx hx')⟩
  have hgψ : ∀ x, grad ψ x = grad φ₁ x - grad φ₂ x :=
    grad_sub (h1.differentiable one_ne_zero) (h2.differentiable one_ne_zero)
  have hg1 := continuous_grad h1
  have hg2 := continuous_grad h2
  have hgψc := continuous_grad hψ
  set w : (Fin (n + 1) → ℝ) → ℝ := fun x => dot (J (grad φ₁ x) - J (grad φ₂ x)) (grad ψ x) with hwdef
  have hwc : Continuous w := continuous_dot ((hJc.comp hg1).sub (hJc.comp hg2)) hgψc
  have hwpos : ∀ x, grad φ₁ x ≠ grad φ₂ x → 0 < w x := fun x he => by
    simp only [hwdef, hgψ]; exact hJ _ _ he
  have hw0 : ∀ x, 0 ≤ w x := by
    intro x
    by_cases he : grad φ₁ x = grad φ₂ x
    · simp only [hwdef, hgψ, he, sub_self]; simp [dot]
    · exact (hwpos x he).le
  have hint : ∫ x in Icc a b, w x = 0 := by
    have e1 := hw1 ψ hT
    have e2 := hw2 ψ hT
    have i1 : IntegrableOn (fun x => dot (J (grad φ₁ x)) (grad ψ x)) (Icc a b) :=
      (continuous_dot (hJc.comp hg1) hgψc).continuousOn.integrableOn_compact isCompact_Icc
    have i2 : IntegrableOn (fun x => dot (J (grad φ₂ x)) (grad ψ x)) (Icc a b) :=
      (continuous_dot (hJc.comp hg2) hgψc).continuousOn.integrableOn_compact isCompact_Icc
    have hfun : (fun x => w x) =
        fun x => dot (J (grad φ₁ x)) (grad ψ x) - dot (J (grad φ₂ x)) (grad ψ x) := by
      funext x; simp only [hwdef]; exact dot_sub_left _ _ _
    rw [hfun, integral_sub i1 i2, e1, e2, sub_self]
  have hae : w =ᵐ[volume.restrict (Icc a b)] 0 :=
    (setIntegral_eq_zero_iff_of_nonneg_ae (ae_of_all _ hw0)
      (hwc.continuousOn.integrableOn_compact isCompact_Icc)).1 hint
  have hae' : w =ᵐ[volume.restrict (openBox a b)] 0 :=
    ae_restrict_of_ae_restrict_of_subset (openBox_subset a b) hae
  have heq := Measure.eqOn_open_of_ae_eq hae' (isOpen_openBox a b) hwc.continuousOn continuousOn_const
  have hgrad0 : ∀ x ∈ openBox a b, ∀ v, fderiv ℝ ψ x v = 0 := by
    intro x hx
    have hgx : grad φ₁ x = grad φ₂ x := by
      by_contra he
      have h0 := heq hx
      have := hwpos x he
      simp only [Pi.zero_apply] at h0
      linarith
    apply clm_eq_zero
    intro i
    have := congrFun (hgψ x) i
    rw [hgx, sub_self] at this
    simpa [grad, pdi] using this
  intro x hx
  by_cases hxo : x ∈ openBox a b
  · have ha_bd : ψ a = 0 := hT.2 a ⟨le_refl a, hab⟩ (fun h => lt_irrefl _ (h 0 trivial).1)
    have hpo : ∀ t ∈ Ioo (0 : ℝ) 1, a + t • (x - a) ∈ openBox a b := by
      intro t ht i _
      have hxi := hxo i trivial
      simp only [Pi.add_apply, Pi.smul_apply, Pi.sub_apply, smul_eq_mul]
      have hd : 0 < x i - a i := by linarith [hxi.1]
      constructor
      · nlinarith [mul_pos ht.1 hd]
      · nlinarith [mul_lt_mul_of_pos_right ht.2 hd, hxi.2]
    have hpd : ∀ t : ℝ, HasDerivAt (fun t : ℝ => a + t • (x - a)) (x - a) t := by
      intro t
      simpa using ((hasDerivAt_id t).smul_const (x - a)).const_add a
    have hgd : ∀ t ∈ Ioo (0 : ℝ) 1, HasDerivAt (fun t : ℝ => ψ (a + t • (x - a))) 0 t := by
      intro t ht
      have := (hψ.differentiable one_ne_zero (a + t • (x - a))).hasFDerivAt.comp_hasDerivAt t (hpd t)
      rwa [hgrad0 _ (hpo t ht)] at this
    have hgc : ContinuousOn (fun t : ℝ => ψ (a + t • (x - a))) (Icc 0 1) :=
      (hψ.continuous.comp (continuous_const.add (continuous_id.smul continuous_const))).continuousOn
    obtain ⟨c, _, hc⟩ := exists_hasDerivAt_eq_slope (fun t : ℝ => ψ (a + t • (x - a)))
      (fun _ => (0 : ℝ)) zero_lt_one hgc hgd
    simp only [one_smul, zero_smul, add_zero, add_sub_cancel, ha_bd, sub_zero, div_one] at hc
    exact sub_eq_zero.1 hc.symm
  · exact hbd x hx hxo

/-- B3 (general): STRONG SOLUTIONS ARE WEAK SOLUTIONS (Dirichlet test class), for a flux that is C^1 on an open set
    W containing the box, via Mathlib's divergence theorem on boxes -/
theorem strong_is_weak_on {J : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)} {σ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} {φ : (Fin (n + 1) → ℝ) → ℝ} (hab : a ≤ b) {W : Set (Fin (n + 1) → ℝ)}
    (hW : IsOpen W) (hUW : Icc a b ⊆ W) (hV : ∀ i, ContDiffOn ℝ 1 (fun x => J (grad φ x) i) W)
    (hdiv : ∀ x ∈ openBox a b, divV (fun i x => J (grad φ x) i) x = σ x) :
    IsWeakSol J σ a b φ := by
  intro η hη
  set V : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ := fun i x => J (grad φ x) i with hVdef
  have hVi : ∀ i, ContDiffOn ℝ 1 (V i) W := hV
  have hηd := hη.1.differentiable one_ne_zero
  have hηc := hη.1.continuous
  have hgη := continuous_pdi hη.1
  have hVd : ∀ i, ∀ x ∈ W, HasFDerivAt (V i) (fderiv ℝ (V i) x) x := fun i x hx =>
    (((hVi i).differentiableOn one_ne_zero x hx).differentiableAt (hW.mem_nhds hx)).hasFDerivAt
  have hVc : ∀ i, ContinuousOn (V i) (Icc a b) := fun i => ((hVi i).continuousOn).mono hUW
  have hDVc : ∀ i, ContinuousOn (fun x => fderiv ℝ (V i) x (Pi.single i 1)) (Icc a b) := fun i =>
    (((hVi i).continuousOn_fderiv_of_isOpen hW le_rfl).clm_apply continuousOn_const).mono hUW
  have hint : ContinuousOn (fun x => ∑ i, ((η x • fderiv ℝ (V i) x + V i x • fderiv ℝ η x)
      (Pi.single i 1))) (Icc a b) := by
    simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, smul_eq_mul]
    exact continuousOn_finsetSum _ fun i _ =>
      (hηc.continuousOn.mul (hDVc i)).add ((hVc i).mul (hgη i).continuousOn)
  have hdivthm := integral_divergence_of_hasFDerivAt_off_countable' a b hab
    (fun i x => η x * V i x) (fun i x => η x • fderiv ℝ (V i) x + V i x • fderiv ℝ η x) ∅
    countable_empty (fun i => hηc.continuousOn.mul (hVc i))
    (fun x hx i => (hηd x).hasFDerivAt.mul (hVd i x (hUW (openBox_subset a b hx.1))))
    (hint.integrableOn_compact isCompact_Icc)
  have hface : ∀ (i : Fin (n + 1)) (c : ℝ), (c = a i ∨ c = b i) →
      ∀ y ∈ Icc (a ∘ Fin.succAbove i) (b ∘ Fin.succAbove i),
      η (Fin.insertNth i c y) * V i (Fin.insertNth i c y) = 0 := by
    intro i c hc y hy
    have hci : c ∈ Icc (a i) (b i) := by
      rcases hc with rfl | rfl
      · exact ⟨le_rfl, hab i⟩
      · exact ⟨hab i, le_rfl⟩
    have hmemI : Fin.insertNth i c y ∈ Icc a b := Fin.insertNth_mem_Icc.2 ⟨hci, hy⟩
    rw [hη.2 _ hmemI, zero_mul]
    intro hmem
    have := hmem i trivial
    rw [Fin.insertNth_apply_same] at this
    rcases hc with rfl | rfl
    · exact lt_irrefl _ this.1
    · exact lt_irrefl _ this.2
  have hR : (∑ i : Fin (n + 1), ((∫ x in Icc (a ∘ Fin.succAbove i) (b ∘ Fin.succAbove i),
      η (Fin.insertNth i (b i) x) * V i (Fin.insertNth i (b i) x)) -
      ∫ x in Icc (a ∘ Fin.succAbove i) (b ∘ Fin.succAbove i),
      η (Fin.insertNth i (a i) x) * V i (Fin.insertNth i (a i) x))) = 0 := by
    refine Finset.sum_eq_zero (fun i _ => ?_)
    rw [setIntegral_eq_zero_of_forall_eq_zero (hface i (b i) (Or.inr rfl)),
      setIntegral_eq_zero_of_forall_eq_zero (hface i (a i) (Or.inl rfl)), sub_self]
  rw [hR] at hdivthm
  have hpt : ∀ x, (∑ i, ((η x • fderiv ℝ (V i) x + V i x • fderiv ℝ η x) (Pi.single i 1))) =
      η x * divV V x + dot (J (grad φ x)) (grad η x) := by
    intro x
    simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, smul_eq_mul, divV,
      dot, grad, pdi, hVdef, Finset.sum_add_distrib, Finset.mul_sum]
  simp only [hpt] at hdivthm
  have i1 : IntegrableOn (fun x => η x * divV V x) (Icc a b) := by
    refine ContinuousOn.integrableOn_compact isCompact_Icc ?_
    unfold divV
    exact hηc.continuousOn.mul (continuousOn_finsetSum _ fun i _ => hDVc i)
  have i2 : IntegrableOn (fun x => dot (J (grad φ x)) (grad η x)) (Icc a b) := by
    refine ContinuousOn.integrableOn_compact isCompact_Icc ?_
    unfold dot
    exact continuousOn_finsetSum _ fun i _ => (hVc i).mul (hgη i).continuousOn
  rw [integral_add i1 i2] at hdivthm
  have hsame : ∫ x in Icc a b, η x * divV V x = ∫ x in Icc a b, σ x * η x := by
    refine setIntegral_congr_fun measurableSet_Icc (fun x hx => ?_)
    by_cases hxo : x ∈ openBox a b
    · rw [hdiv x hxo, mul_comm]
    · rw [hη.2 x hx hxo, zero_mul, mul_zero]
  linarith

/-- B3: STRONG SOLUTIONS ARE WEAK SOLUTIONS (Dirichlet test class), flux C^1 on all of R^(n+1) -/
theorem strong_is_weak {J : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)} {σ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} {φ : (Fin (n + 1) → ℝ) → ℝ} (hab : a ≤ b)
    (hV : ∀ i, ContDiff ℝ 1 (fun x => J (grad φ x) i))
    (hdiv : ∀ x ∈ openBox a b, divV (fun i x => J (grad φ x) i) x = σ x) :
    IsWeakSol J σ a b φ :=
  strong_is_weak_on hab isOpen_univ (subset_univ _) (fun i => (hV i).contDiffOn) hdiv

/-- B3': STRONG UNIQUENESS (Dirichlet) -/
theorem strong_unique {J : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)} {σ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} {φ₁ φ₂ : (Fin (n + 1) → ℝ) → ℝ} (hab : a ≤ b)
    (hJ : StrictMonoFlux J) (hJc : Continuous J) (h1 : ContDiff ℝ 1 φ₁) (h2 : ContDiff ℝ 1 φ₂)
    (hV1 : ∀ i, ContDiff ℝ 1 (fun x => J (grad φ₁ x) i))
    (hV2 : ∀ i, ContDiff ℝ 1 (fun x => J (grad φ₂ x) i))
    (he1 : ∀ x ∈ openBox a b, divV (fun i x => J (grad φ₁ x) i) x = σ x)
    (he2 : ∀ x ∈ openBox a b, divV (fun i x => J (grad φ₂ x) i) x = σ x)
    (hbd : ∀ x ∈ Icc a b, x ∉ openBox a b → φ₁ x = φ₂ x) :
    ∀ x ∈ Icc a b, φ₁ x = φ₂ x :=
  weak_unique hab hJ hJc h1 h2 (strong_is_weak hab hV1 he1) (strong_is_weak hab hV2 he2) hbd

/-- B4 (weak): form B's AQUAL equation with Dirichlet data has at most one C^1 weak solution on the box -/
theorem formB_weak_unique {G a0 : ℝ} (ha : 0 < a0) {ρ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} {φ₁ φ₂ : (Fin (n + 1) → ℝ) → ℝ} (hab : a ≤ b)
    (h1 : ContDiff ℝ 1 φ₁) (h2 : ContDiff ℝ 1 φ₂)
    (hw1 : IsWeakSol (JB a0) (fun x => 4 * Real.pi * G * ρ x) a b φ₁)
    (hw2 : IsWeakSol (JB a0) (fun x => 4 * Real.pi * G * ρ x) a b φ₂)
    (hbd : ∀ x ∈ Icc a b, x ∉ openBox a b → φ₁ x = φ₂ x) :
    ∀ x ∈ Icc a b, φ₁ x = φ₂ x :=
  weak_unique hab (JB_strictMono ha) (JB_continuous ha) h1 h2 hw1 hw2 hbd

/-- B4 (strong): div(mu(|grad phi|/a0) grad phi) = 4 pi G rho on the open box, phi1 = phi2 on the boundary,
    C^1 potentials with C^1 fluxes: phi1 = phi2 on the box -/
theorem formB_strong_unique {G a0 : ℝ} (ha : 0 < a0) {ρ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} {φ₁ φ₂ : (Fin (n + 1) → ℝ) → ℝ} (hab : a ≤ b)
    (h1 : ContDiff ℝ 1 φ₁) (h2 : ContDiff ℝ 1 φ₂)
    (hV1 : ∀ i, ContDiff ℝ 1 (fun x => JB a0 (grad φ₁ x) i))
    (hV2 : ∀ i, ContDiff ℝ 1 (fun x => JB a0 (grad φ₂ x) i))
    (he1 : ∀ x ∈ openBox a b, divV (fun i x => JB a0 (grad φ₁ x) i) x = 4 * Real.pi * G * ρ x)
    (he2 : ∀ x ∈ openBox a b, divV (fun i x => JB a0 (grad φ₂ x) i) x = 4 * Real.pi * G * ρ x)
    (hbd : ∀ x ∈ Icc a b, x ∉ openBox a b → φ₁ x = φ₂ x) :
    ∀ x ∈ Icc a b, φ₁ x = φ₂ x :=
  strong_unique hab (JB_strictMono ha) (JB_continuous ha) h1 h2 hV1 hV2 he1 he2 hbd

/-- the linear Poisson problem (Newtonian potential; QUMOND's second, linear step) with Dirichlet data -/
theorem poisson_unique {σ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} {φ₁ φ₂ : (Fin (n + 1) → ℝ) → ℝ} (hab : a ≤ b)
    (h1 : ContDiff ℝ 1 φ₁) (h2 : ContDiff ℝ 1 φ₂)
    (hV1 : ∀ i, ContDiff ℝ 1 (fun x => grad φ₁ x i))
    (hV2 : ∀ i, ContDiff ℝ 1 (fun x => grad φ₂ x i))
    (he1 : ∀ x ∈ openBox a b, divV (fun i x => grad φ₁ x i) x = σ x)
    (he2 : ∀ x ∈ openBox a b, divV (fun i x => grad φ₂ x i) x = σ x)
    (hbd : ∀ x ∈ Icc a b, x ∉ openBox a b → φ₁ x = φ₂ x) :
    ∀ x ∈ Icc a b, φ₁ x = φ₂ x :=
  strong_unique (J := id) hab id_strictMono continuous_id h1 h2 hV1 hV2 he1 he2 hbd

/-! ### MUTATE M2, library side: the boundary condition cannot be dropped -/

theorem grad_const (c : ℝ) (x : Fin (n + 1) → ℝ) : grad (fun _ : Fin (n + 1) → ℝ => c) x = 0 := by
  funext i; simp [grad, pdi]

theorem grad_coord0 (x : Fin (n + 1) → ℝ) : grad (fun y : Fin (n + 1) → ℝ => y 0) x = e0 1 := by
  funext i
  simp only [grad, pdi, e0]
  rw [(hasFDerivAt_apply (𝕜 := ℝ) (0 : Fin (n + 1)) x).fderiv]
  simp [Pi.single_apply, eq_comm]

theorem divV_const (c : Fin (n + 1) → ℝ) (x : Fin (n + 1) → ℝ) :
    divV (fun i (_ : Fin (n + 1) → ℝ) => c i) x = 0 := by
  simp [divV]

/-- without phi1 = phi2 on the boundary, two distinct C^1 solutions of form B's equation with rho = 0 exist on the
    unit box: phi1 = 0 and phi2 = x_0 -/
theorem no_bc_not_unique {G a0 : ℝ} :
    ∃ φ₁ φ₂ : (Fin (n + 1) → ℝ) → ℝ, ContDiff ℝ 1 φ₁ ∧ ContDiff ℝ 1 φ₂ ∧
      (∀ i, ContDiff ℝ 1 (fun x => JB a0 (grad φ₁ x) i)) ∧
      (∀ i, ContDiff ℝ 1 (fun x => JB a0 (grad φ₂ x) i)) ∧
      (∀ x ∈ openBox (0 : Fin (n + 1) → ℝ) 1,
        divV (fun i x => JB a0 (grad φ₁ x) i) x = 4 * Real.pi * G * 0) ∧
      (∀ x ∈ openBox (0 : Fin (n + 1) → ℝ) 1,
        divV (fun i x => JB a0 (grad φ₂ x) i) x = 4 * Real.pi * G * 0) ∧
      ∃ x ∈ Icc (0 : Fin (n + 1) → ℝ) 1, φ₁ x ≠ φ₂ x := by
  have hc1 : ∀ i, (fun x => JB a0 (grad (fun _ : Fin (n + 1) → ℝ => (0 : ℝ)) x) i) =
      fun _ => JB a0 (0 : Fin (n + 1) → ℝ) i := fun i => by funext x; rw [grad_const]
  have hc2 : ∀ i, (fun x => JB a0 (grad (fun y : Fin (n + 1) → ℝ => y 0) x) i) =
      fun _ => JB a0 (e0 (n := n) 1) i := fun i => by funext x; rw [grad_coord0]
  refine ⟨fun _ => 0, fun y => y 0, contDiff_const, contDiff_apply ℝ ℝ 0, ?_, ?_, ?_, ?_, ?_⟩
  · intro i; rw [hc1 i]; exact contDiff_const
  · intro i; rw [hc2 i]; exact contDiff_const
  · intro x _
    have : (fun i x => JB a0 (grad (fun _ : Fin (n + 1) → ℝ => (0 : ℝ)) x) i) =
        fun i (_ : Fin (n + 1) → ℝ) => JB a0 (0 : Fin (n + 1) → ℝ) i := by
      funext i; exact hc1 i
    rw [this, divV_const]; ring
  · intro x _
    have : (fun i x => JB a0 (grad (fun y : Fin (n + 1) → ℝ => y 0) x) i) =
        fun i (_ : Fin (n + 1) → ℝ) => JB a0 (e0 (n := n) 1) i := by
      funext i; exact hc2 i
    rw [this, divV_const]; ring
  · refine ⟨fun _ => 1 / 2, ⟨fun i => by norm_num, fun i => by norm_num⟩, ?_⟩
    norm_num

end ELV2
