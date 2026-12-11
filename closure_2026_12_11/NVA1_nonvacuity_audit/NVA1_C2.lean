import ELV1.Spherical3
import ELV1.Domain3
import ELV1.Wave4
import ELV2.Wire
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension

/-!
# NVA1 part C, file 2 — witnesses for ELV1's 3-D calculus of variations (S2b 3-D), the wave identities of
# ELV1 A3 (S14b) and ELV2's uniqueness theorems (S10c-disc)

Lane NVA1 (closure_2026_12_11/NVA1_nonvacuity_audit/FROZEN_CRITERIA.md).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Space R^3 = `Fin 3 → ℝ` (n = 2), box [0, 1]^3. Test functions: a C^infinity bump of Mathlib (`ContDiffBump`),
centre (1/2, 1/2, 1/2), radii 1/8 and 1/4 in the sup norm; it is 1 at the centre and its closed support lies in the
open box. It is a member of ELV1's `IsTest3`, `IsTestU` and ELV2's `IsDirTest` (all C^1 classes, finite index).
-/

open Set Filter Topology MeasureTheory Finset

namespace NVA1.C

open ELV1.D3

/-! ## the bump and the three test classes -/

/-- the centre of the unit box -/
noncomputable def bc : Fin 3 → ℝ := fun _ => 1 / 2

/-- a smooth bump at the centre -/
noncomputable def bump3 : ContDiffBump bc := ⟨1 / 8, 1 / 4, by norm_num, by norm_num⟩

/-- the test function -/
noncomputable def eta3 : (Fin 3 → ℝ) → ℝ := fun x => bump3 x

theorem eta3_contDiff : ContDiff ℝ 1 eta3 := bump3.contDiff

theorem eta3_compact : HasCompactSupport eta3 := bump3.hasCompactSupport

theorem closedBall_sub_openBox : Metric.closedBall bc (1 / 4) ⊆ openBox (0 : Fin 3 → ℝ) 1 := by
  intro x hx
  simp only [openBox, Set.mem_pi, Set.mem_univ, true_implies, Set.mem_Ioo, Pi.zero_apply, Pi.one_apply]
  intro i
  have h := (dist_le_pi_dist x bc i).trans (Metric.mem_closedBall.1 hx)
  rw [Real.dist_eq] at h
  have h2 := abs_le.1 h
  simp only [bc] at h2
  constructor <;> linarith [h2.1, h2.2]

theorem eta3_tsupport : tsupport eta3 ⊆ openBox (0 : Fin 3 → ℝ) 1 := by
  have e : tsupport eta3 = Metric.closedBall bc (1 / 4) := bump3.tsupport_eq
  rw [e]; exact closedBall_sub_openBox

theorem eta3_center : eta3 bc = 1 :=
  bump3.one_of_mem_closedBall (by
    rw [Metric.mem_closedBall, dist_self]; exact bump3.rIn_pos.le)

theorem bc_mem : bc ∈ openBox (0 : Fin 3 → ℝ) 1 :=
  closedBall_sub_openBox (Metric.mem_closedBall_self (by norm_num))

/-- ELV1's box test class (C^1, compact support inside the open box) holds a non-zero element -/
theorem nontrivial_IsTest3 : IsTest3 (0 : Fin 3 → ℝ) 1 eta3 ∧ eta3 bc ≠ 0 :=
  ⟨⟨eta3_contDiff, eta3_compact, eta3_tsupport⟩, by rw [eta3_center]; norm_num⟩

/-- ELV1's test class on an open set U holds a non-zero element (U = the open unit box) -/
theorem nontrivial_IsTestU : IsTestU (openBox (0 : Fin 3 → ℝ) 1) eta3 ∧ eta3 bc ≠ 0 :=
  ⟨⟨eta3_contDiff, eta3_compact, eta3_tsupport⟩, by rw [eta3_center]; norm_num⟩

/-- ELV2's Dirichlet test class holds a non-zero element -/
theorem nontrivial_IsDirTest : ELV2.IsDirTest (0 : Fin 3 → ℝ) 1 eta3 ∧ eta3 bc ≠ 0 :=
  ⟨⟨eta3_contDiff, fun x _ hx => image_eq_zero_of_notMem_tsupport (fun h => hx (eta3_tsupport h))⟩,
    by rw [eta3_center]; norm_num⟩

theorem isOpen_U : IsOpen (openBox (0 : Fin 3 → ℝ) 1) := isOpen_openBox _ _

theorem isBounded_U : Bornology.IsBounded (openBox (0 : Fin 3 → ℝ) 1) :=
  (isCompact_Icc (a := (0 : Fin 3 → ℝ)) (b := 1)).isBounded.subset (openBox_subset _ _)

theorem zero_le_one3 : (0 : Fin 3 → ℝ) ≤ 1 := fun _ => zero_le_one

/-! ## fields: phi = x_0 (gradient e_0, |grad phi| = 1) and psi = (x_0 - 1/2)^2 (a null on x_0 = 1/2) -/

/-- phi = x_0 -/
def phiX : (Fin 3 → ℝ) → ℝ := fun x => x 0

theorem phiX_contDiff : ContDiff ℝ 2 phiX := contDiff_apply ℝ ℝ 0

theorem pdi_phiX (i : Fin 3) (x : Fin 3 → ℝ) : pdi phiX i x = (Pi.single i (1 : ℝ) : Fin 3 → ℝ) 0 :=
  pdi_coord 0 i

theorem gsq_phiX (x : Fin 3 → ℝ) : gsq phiX x = 1 := by
  simp only [gsq, pdi_phiX]
  simp [Pi.single_apply, Fin.sum_univ_three]

/-- psi = (x_0 - 1/2)^2 -/
noncomputable def psiQ : (Fin 3 → ℝ) → ℝ := fun x => (x 0 - 1 / 2) ^ 2

theorem psiQ_contDiff : ContDiff ℝ 2 psiQ := ((contDiff_apply ℝ ℝ 0).sub contDiff_const).pow 2

theorem gsq_psiQ_bc : gsq psiQ bc = 0 := by
  have hd : DifferentiableAt ℝ (fun y : Fin 3 → ℝ => y 0 - 1 / 2) bc := by fun_prop
  have e : ∀ i, pdi psiQ i bc = 0 := by
    intro i
    have := pdi_pow2 hd i
    show pdi (fun y : Fin 3 → ℝ => (y 0 - 1 / 2) ^ 2) i bc = 0
    rw [this]; simp [bc]
  simp [gsq, e]

/-- psi is not constant -/
theorem psiQ_nonconst : psiQ 0 ≠ psiQ bc := by simp [psiQ, bc]

/-! ## ELV1.D3: A1 (box), A2 (nulls, any bounded open U), A1f (spherical) -/

theorem w_first_variation3 : True := by
  have h := first_variation3 (n := 2) (L := fun s => s) (L' := fun _ => 1) (ρ := fun _ => 1) (φ := psiQ)
    (η := eta3) (a := 0) (b := 1) (fun s => hasDerivAt_id' s) continuous_const continuousOn_const
    (psiQ_contDiff.of_le (by norm_num)) eta3_contDiff
  trivial

/-- by design the hypothesis forces f = 0 on the open box (its conclusion); the witness is f = 0; the class
    `IsTest3` it quantifies over is non-trivial (`nontrivial_IsTest3`) -/
theorem w_fundamental_lemma3 : ∀ x ∈ openBox (0 : Fin 3 → ℝ) 1, (fun _ : Fin 3 → ℝ => (0 : ℝ)) x = 0 :=
  fundamental_lemma3 continuousOn_const (fun η _ => by simp)

theorem w_flux_eq : flux (LB' 1 1) phiX 0 bc =
    1 / (4 * Real.pi * 1) * (DRV1.muB (Real.sqrt (gsq phiX bc) / 1) * pdi phiX 0 bc) :=
  flux_eq one_pos one_pos (by rw [gsq_phiX]; norm_num) 0

theorem w_formB_stationary3_iff : True := by
  have h := formB_stationary3_iff (n := 2) (G := 1) (a0 := 1) one_pos one_pos (ρ := fun _ => 1) (φ := phiX)
    (a := 0) (b := 1) zero_le_one3 phiX_contDiff continuousOn_const (fun x _ => by rw [gsq_phiX]; norm_num)
  trivial

theorem w_formB_stationary3_iff_all : True := by
  have h := formB_stationary3_iff_all (n := 2) (G := 1) (a0 := 1) one_pos one_pos (ρ := fun _ => 1)
    (φ := psiQ) (a := 0) (b := 1) zero_le_one3 psiQ_contDiff continuousOn_const
  trivial

theorem fluxL_contDiffOn (i : Fin 3) :
    ContDiffOn ℝ 1 (flux (fun _ => 1) psiQ i) univ := by
  have h : ContDiff ℝ 1 (fun x => 2 * 1 * pdi psiQ i x) := contDiff_const.mul (contDiff_pdi psiQ_contDiff i)
  exact h.contDiffOn

theorem w_stationaryU_iff : True := by
  have h := stationaryU_iff (n := 2) (L := fun s => s) (L' := fun _ => 1) (ρ := fun _ => 1) (φ := psiQ)
    (U := openBox 0 1) (V := univ) isOpen_U isBounded_U (fun s => hasDerivAt_id' s) continuous_const
    continuousOn_const (psiQ_contDiff.of_le (by norm_num)) isOpen_univ (subset_univ _) fluxL_contDiffOn
  trivial

theorem w_formB_stationaryU_iff : True := by
  have h := formB_stationaryU_iff (n := 2) (G := 1) (a0 := 1) one_pos one_pos (ρ := fun _ => 1) (φ := psiQ)
    isOpen_U isBounded_U psiQ_contDiff continuousOn_const
  trivial

theorem w_formB_weakU_iff : True := by
  have h := formB_weakU_iff (n := 2) (G := 1) (a0 := 1) one_pos one_pos (ρ := fun _ => 1) (φ := psiQ)
    isOpen_U isBounded_U (psiQ_contDiff.of_le (by norm_num)) continuousOn_const
  trivial

/-- the source of a C^2 field: rho = div J(grad psi) (A1's flux), continuous -/
noncomputable def rhoOf (φ : (Fin 3 → ℝ) → ℝ) : (Fin 3 → ℝ) → ℝ := fun x => divV (flux (LB' 1 1) φ) x

theorem rhoOf_continuous {φ : (Fin 3 → ℝ) → ℝ} (hφ : ContDiff ℝ 2 φ) : Continuous (rhoOf φ) := by
  unfold rhoOf divV
  exact continuous_finsetSum _ fun i _ =>
    ((flux_contDiff one_pos one_pos hφ i).continuous_fderiv one_ne_zero).clm_apply continuous_const

/-- every C^2 field is a stationary point of form B on U for its own source (a stationary-point generator) -/
theorem stationary_of_source {φ : (Fin 3 → ℝ) → ℝ} (hφ : ContDiff ℝ 2 φ) :
    StationaryU (fun s => 1 ^ 2 / (8 * Real.pi * 1) * DRV1.F (s / 1 ^ 2)) (rhoOf φ) (openBox 0 1) φ := by
  refine (formB_stationaryU_iff one_pos one_pos isOpen_U isBounded_U hφ
    (rhoOf_continuous hφ).continuousOn).2 (fun x _ => ?_)
  have hpi := Real.pi_pos
  have e := divV_formB (G := 1) (a0 := 1) one_pos one_pos hφ x
  simp only [rhoOf]
  rw [e]
  field_simp

/-- N4 on U, met with a non-constant stationary field that has a null inside U (psi = (x_0 - 1/2)^2 at the
    centre); the theorem then gives rho = 0 there -/
theorem w_null_forces_vacuumU : rhoOf psiQ bc = 0 :=
  null_forces_vacuumU (n := 2) (G := 1) (a0 := 1) one_pos one_pos isOpen_U isBounded_U psiQ_contDiff
    (rhoOf_continuous psiQ_contDiff).continuousOn (stationary_of_source psiQ_contDiff) bc_mem gsq_psiQ_bc

theorem w_Jv_contDiff : ContDiff ℝ 1 (Jv (n := 2) 1) := Jv_contDiff one_pos

/-- spherical consistency at x = (1, 1, 1), for the radial potential Phi(r) = r (g = 1) -/
theorem w_spherical_consistency : True := by
  have hx : 0 < Nrm (fun _ => 1) := by
    unfold Nrm; apply Real.sqrt_pos.2; simp
  have h := spherical_consistency (G := 1) (a0 := 1) (Φ := fun s => s) (g := fun _ => 1) (ρr := fun _ => 1)
    (fun s _ => hasDerivAt_id' s) (fun _ _ => one_pos) hx (hasDerivAt_const _ _)
  trivial

/-! ## ELV1 A3: the energy identity, constant medium K = 1, G = identity, psi = x_0 x_1 -/

theorem w_energy_identity : True := by
  have h := energy_identity (K := fun _ => 1) (G := fun i j _ => if i = j then 1 else 0)
    (ψ := fun y : Fin 4 → ℝ => y 0 * y 1) (x := 0) (by fun_prop) (differentiableAt_const _)
    (fun i j => differentiableAt_const _) (pdi_const _ _) (fun i j => pdi_const _ _)
    (fun i j => by by_cases h : i = j <;> simp [h, Ne.symm])
  trivial

/-! ## ELV2 -/

namespace ELV2w

open ELV2

theorem w_JB_strictMono : StrictMonoFlux (n := 2) (JB 1) := JB_strictMono one_pos

theorem gradX (x : Fin 3 → ℝ) : grad phiX x = e0 1 := grad_coord0 x

theorem JB_flux_const (i : Fin 3) :
    (fun x => JB 1 (grad phiX x) i) = fun _ => JB 1 (e0 (n := 2) 1) i := by
  funext x; rw [gradX]

theorem JB_flux_field :
    (fun i x => JB 1 (grad phiX x) i) = fun i (_ : Fin 3 → ℝ) => JB 1 (e0 (n := 2) 1) i := by
  funext i x; rw [gradX]

theorem JB_div (G : ℝ) : ∀ x ∈ ELV2.openBox (0 : Fin 3 → ℝ) 1,
    ELV2.divV (fun i x => JB 1 (grad phiX x) i) x = 4 * Real.pi * G * (fun _ => (0 : ℝ)) x := by
  intro x _; rw [JB_flux_field, divV_const]; ring

theorem JB_V (i : Fin 3) : ContDiff ℝ 1 (fun x => JB 1 (grad phiX x) i) := by
  rw [JB_flux_const]; exact contDiff_const

theorem weakX (G : ℝ) : IsWeakSol (JB 1) (fun x => 4 * Real.pi * G * (fun _ => (0 : ℝ)) x) 0 1 phiX :=
  strong_is_weak zero_le_one3 JB_V (JB_div G)

theorem w_strong_is_weak_on : IsWeakSol (JB 1) (fun x => 4 * Real.pi * 1 * (fun _ => (0 : ℝ)) x) 0 1 phiX :=
  strong_is_weak_on zero_le_one3 isOpen_univ (subset_univ _) (fun i => (JB_V i).contDiffOn) (JB_div 1)

theorem w_weak_unique : ∀ x ∈ Icc (0 : Fin 3 → ℝ) 1, phiX x = phiX x :=
  weak_unique zero_le_one3 (JB_strictMono one_pos) (JB_continuous one_pos)
    (phiX_contDiff.of_le (by norm_num)) (phiX_contDiff.of_le (by norm_num)) (weakX 1) (weakX 1)
    (fun _ _ _ => rfl)

theorem w_formB_weak_unique : ∀ x ∈ Icc (0 : Fin 3 → ℝ) 1, phiX x = phiX x :=
  formB_weak_unique (G := 1) one_pos zero_le_one3
    (phiX_contDiff.of_le (by norm_num)) (phiX_contDiff.of_le (by norm_num)) (weakX 1) (weakX 1)
    (fun _ _ _ => rfl)

theorem w_formB_strong_unique : ∀ x ∈ Icc (0 : Fin 3 → ℝ) 1, phiX x = phiX x :=
  formB_strong_unique (G := 1) (ρ := fun _ => 0) one_pos zero_le_one3
    (phiX_contDiff.of_le (by norm_num)) (phiX_contDiff.of_le (by norm_num)) JB_V JB_V (JB_div 1) (JB_div 1)
    (fun _ _ _ => rfl)

theorem gradX_comp (i : Fin 3) : (fun x => grad phiX x i) = fun _ => e0 (n := 2) 1 i := by
  funext x; rw [gradX]

theorem w_poisson_unique : ∀ x ∈ Icc (0 : Fin 3 → ℝ) 1, phiX x = phiX x :=
  poisson_unique (σ := fun _ => 0) zero_le_one3 (phiX_contDiff.of_le (by norm_num))
    (phiX_contDiff.of_le (by norm_num)) (fun i => by rw [gradX_comp]; exact contDiff_const)
    (fun i => by rw [gradX_comp]; exact contDiff_const)
    (fun x _ => by
      have e : (fun i x => grad phiX x i) = fun i (_ : Fin 3 → ℝ) => e0 (n := 2) 1 i := by
        funext i x; rw [gradX]
      rw [e, divV_const])
    (fun x _ => by
      have e : (fun i x => grad phiX x i) = fun i (_ : Fin 3 → ℝ) => e0 (n := 2) 1 i := by
        funext i x; rw [gradX]
      rw [e, divV_const])
    (fun _ _ _ => rfl)

/-- form B's flux for phi = x_0 (ELV1's form) is constant -/
theorem muflux_phiX : (fun i y => DRV1.muB (Real.sqrt (gsq phiX y) / 1) * ELV1.D3.pdi phiX i y) =
    fun i (_ : Fin 3 → ℝ) => DRV1.muB (1 / 1) * (Pi.single i (1 : ℝ) : Fin 3 → ℝ) 0 := by
  funext i y; rw [gsq_phiX, pdi_phiX, Real.sqrt_one]

theorem stat_phiX : Stationary3 (fun s => 1 ^ 2 / (8 * Real.pi * 1) * DRV1.F (s / 1 ^ 2)) (fun _ => 0)
    (0 : Fin 3 → ℝ) 1 phiX := by
  refine (formB_stationary3_iff one_pos one_pos zero_le_one3 phiX_contDiff continuousOn_const
    (fun x _ => by rw [gsq_phiX]; norm_num)).2 (fun x _ => ?_)
  rw [muflux_phiX]
  simp [ELV1.D3.divV, ELV1.D3.pdi_const]

/-- two stationary points (here the same non-constant field phi = x_0, rho = 0) meet every hypothesis -/
theorem w_stationary_unique : ∀ x ∈ Icc (0 : Fin 3 → ℝ) 1, phiX x = phiX x :=
  stationary_unique (G := 1) (a0 := 1) one_pos one_pos zero_le_one3 phiX_contDiff phiX_contDiff
    continuousOn_const (fun x _ => by rw [gsq_phiX]; norm_num) (fun x _ => by rw [gsq_phiX]; norm_num)
    stat_phiX stat_phiX (fun _ _ _ => rfl)

/-- the uniqueness theorems are not vacuous in their boundary hypothesis either: the record's own mutant shows two
    different solutions exist once the boundary condition is dropped -/
theorem w_no_bc : ∃ φ₁ φ₂ : (Fin 3 → ℝ) → ℝ, ContDiff ℝ 1 φ₁ ∧ ContDiff ℝ 1 φ₂ ∧
      (∀ i, ContDiff ℝ 1 (fun x => JB 1 (grad φ₁ x) i)) ∧
      (∀ i, ContDiff ℝ 1 (fun x => JB 1 (grad φ₂ x) i)) ∧
      (∀ x ∈ ELV2.openBox (0 : Fin 3 → ℝ) 1, ELV2.divV (fun i x => JB 1 (grad φ₁ x) i) x = 4 * Real.pi * 1 * 0) ∧
      (∀ x ∈ ELV2.openBox (0 : Fin 3 → ℝ) 1, ELV2.divV (fun i x => JB 1 (grad φ₂ x) i) x = 4 * Real.pi * 1 * 0) ∧
      ∃ x ∈ Icc (0 : Fin 3 → ℝ) 1, φ₁ x ≠ φ₂ x :=
  no_bc_not_unique

end ELV2w

end NVA1.C
