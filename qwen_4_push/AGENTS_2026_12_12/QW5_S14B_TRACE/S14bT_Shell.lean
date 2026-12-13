/-
QW5_S14B_TRACE — module 1: the graded shell, its smooth core, and the weak-gradient carrier.

The 3-D mixed Sobolev domain of SPINE4 row S14b, built as a completion (module 3).
This module supplies the geometry (the shell is a finite nonempty measure space), the
smooth core `C_c^inf` with outer Dirichlet data (support inside the open ball of radius
`b`, so the outer face carries the zero trace and the inner face carries no condition),
and the `L^2` carrier of the weak gradient: the vector-valued function
`gradVec u x = (∂_j u(x))_j` in `EuclideanSpace ℂ (Fin 3)`.

No record file is edited.
-/
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.InnerProductSpace.Dual
import Mathlib.MeasureTheory.Constructions.HaarToSphere
import Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts
import Mathlib.Analysis.Calculus.FDeriv.Const
import Mathlib.Analysis.Calculus.ContDiff.WithLp
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension
import Mathlib.Analysis.Normed.Module.Completion
import Mathlib.Topology.Algebra.LinearMapCompletion
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.MeasureTheory.SpecificCodomains.WithLp

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT

/-- The ambient Euclidean three-space. -/
abbrev X : Type := EuclideanSpace ℝ (Fin 3)

/-- **The graded shell**: the annulus `a < ‖x‖ < b`. -/
def gradedShell (a b : ℝ) : Set X := {x : X | a < ‖x‖ ∧ ‖x‖ < b}

/-- Lebesgue measure restricted to the graded shell. -/
abbrev shellMeasure (a b : ℝ) : Measure X := volume.restrict (gradedShell a b)

theorem gradedShell_measurable (a b : ℝ) : MeasurableSet (gradedShell a b) :=
  (measurableSet_lt measurable_const continuous_norm.measurable).inter
    (measurableSet_lt continuous_norm.measurable measurable_const)

theorem isOpen_gradedShell (a b : ℝ) : IsOpen (gradedShell a b) :=
  isOpen_Ioo.preimage continuous_norm

theorem gradedShell_subset_closedBall {a b : ℝ} :
    gradedShell a b ⊆ closedBall (0 : X) b := by
  rintro x ⟨-, hx⟩
  simpa [mem_closedBall, dist_zero_right] using hx.le

theorem gradedShell_measure_ne_top {a b : ℝ} (_hb : 0 ≤ b) :
    shellMeasure a b univ ≠ ⊤ := by
  rw [shellMeasure, Measure.restrict_apply MeasurableSet.univ, univ_inter]
  exact ne_top_of_le_ne_top (isCompact_closedBall (0 : X) b).measure_lt_top.ne
    (measure_mono gradedShell_subset_closedBall)

/-- The shell measure is finite on the graded shell (`0 < a < b`). -/
theorem isFiniteMeasure_shellMeasure {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    IsFiniteMeasure (shellMeasure a b) :=
  ⟨lt_top_iff_ne_top.mpr (gradedShell_measure_ne_top (le_of_lt (ha.trans hab)))⟩

theorem norm_single_zero : ‖EuclideanSpace.single (0 : Fin 3) (1 : ℝ)‖ = 1 := by
  rw [EuclideanSpace.single, PiLp.norm_single]
  norm_num

/-- **The shell is nonempty** (`0 < a < b`): the point of norm `(a+b)/2` on the first axis. -/
theorem gradedShell_nonempty {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    (gradedShell a b).Nonempty := by
  refine ⟨((a + b) / 2) • EuclideanSpace.single (0 : Fin 3) (1 : ℝ), ?_, ?_⟩
  · rw [norm_smul, Real.norm_eq_abs, abs_of_pos (by linarith), norm_single_zero, mul_one]
    linarith
  · rw [norm_smul, Real.norm_eq_abs, abs_of_pos (by linarith), norm_single_zero, mul_one]
    linarith

/-- **The shell has positive volume.** -/
theorem gradedShell_measure_pos {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    0 < shellMeasure a b univ := by
  rw [shellMeasure, Measure.restrict_apply_univ]
  exact (isOpen_gradedShell a b).measure_pos volume (gradedShell_nonempty ha hab)

/-! ## The smooth core: `C_c^∞` with outer Dirichlet data -/

/-- **The smooth core of the form domain.** Real-smooth complex-valued functions whose
support stays strictly inside the open ball of radius `b`. They therefore vanish on and
beyond the outer face `‖x‖ = b` (outer Dirichlet data) and carry no condition at the inner
face `‖x‖ = a`; the inner face is free, which is where the natural Neumann condition of
the weak equation lives (record: QW4_S14B_DOMAIN C6). -/
abbrev SmoothShell (b : ℝ) : Type :=
  {u : X → ℂ // ContDiff ℝ ∞ u ∧ tsupport u ⊆ ball (0 : X) b}

namespace SmoothShell

variable {b : ℝ}

theorem contDiff (u : SmoothShell b) : ContDiff ℝ ∞ u.1 := u.2.1

theorem tsupport_subset (u : SmoothShell b) : tsupport u.1 ⊆ ball (0 : X) b := u.2.2

theorem continuous (u : SmoothShell b) : Continuous u.1 := u.contDiff.continuous

/-- Compact support: the topological support is closed and lies in a compact closed ball. -/
theorem hasCompactSupport (u : SmoothShell b) : HasCompactSupport u.1 :=
  IsCompact.of_isClosed_subset (isCompact_closedBall (0 : X) b) (isClosed_tsupport _)
    (u.tsupport_subset.trans ball_subset_closedBall)

theorem memLp_volume (u : SmoothShell b) : MemLp u.1 2 (volume : Measure X) :=
  u.continuous.memLp_of_hasCompactSupport (p := 2) u.hasCompactSupport

theorem memLp {a b : ℝ} (u : SmoothShell b) : MemLp u.1 2 (shellMeasure a b) :=
  u.memLp_volume.restrict _

theorem differentiable (u : SmoothShell b) : Differentiable ℝ u.1 :=
  u.contDiff.differentiable (by simp)

theorem differentiableAt (u : SmoothShell b) (x : X) : DifferentiableAt ℝ u.1 x :=
  u.differentiable x

end SmoothShell

/-! ## The weak-gradient carrier `gradVec` -/

/-- The weak-gradient carrier of a function: the vector of its partial derivatives along
the standard orthonormal frame, as an element of `EuclideanSpace ℂ (Fin 3)`. -/
def gradVec (u : X → ℂ) (x : X) : EuclideanSpace ℂ (Fin 3) :=
  WithLp.toLp 2 (fun j : Fin 3 => fderiv ℝ u x (EuclideanSpace.single j (1 : ℝ)))

theorem gradVec_apply (u : X → ℂ) (x : X) (j : Fin 3) :
    gradVec u x j = fderiv ℝ u x (EuclideanSpace.single j (1 : ℝ)) := by
  simp [gradVec]

/-- **The gradient norm is the ℓ²-sum of the partial derivatives.** -/
theorem norm_gradVec_sq (u : X → ℂ) (x : X) :
    ‖gradVec u x‖ ^ 2 = ∑ j : Fin 3, ‖fderiv ℝ u x (EuclideanSpace.single j (1 : ℝ))‖ ^ 2 := by
  have h := PiLp.norm_sq_eq_of_L2 (fun _ : Fin 3 => ℂ) (gradVec u x)
  simpa [gradVec_apply] using h

/-- **The directional derivative is controlled by the gradient carrier.** For every
direction `θ`, `‖D u(x) θ‖ ≤ ‖θ‖ ‖gradVec u x‖`. This is the only place where the `ℓ²`
structure of the codomain enters; it is the finite-dimensional Cauchy–Schwarz. -/
theorem norm_fderiv_apply_le {u : X → ℂ} (x : X) (θ : X) :
    ‖fderiv ℝ u x θ‖ ≤ ‖θ‖ * ‖gradVec u x‖ := by
  set c : Fin 3 → ℂ := fun j => fderiv ℝ u x (EuclideanSpace.single j (1 : ℝ)) with hc
  have hθ : θ = ∑ j : Fin 3, (θ j) • EuclideanSpace.single j (1 : ℝ) := by
    conv_lhs => rw [← (EuclideanSpace.basisFun (Fin 3) ℝ).sum_repr θ]
    simp [EuclideanSpace.basisFun_apply]
  have h1 : fderiv ℝ u x θ = ∑ j : Fin 3, (θ j : ℂ) * c j := by
    conv_lhs => rw [hθ]
    rw [map_sum]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [ContinuousLinearMap.map_smul, Complex.real_smul]
  have h2 : ‖∑ j : Fin 3, (θ j : ℂ) * c j‖ ≤ ∑ j : Fin 3, ‖θ j‖ * ‖c j‖ := by
    have h := norm_sum_le (Finset.univ : Finset (Fin 3)) (fun j => (θ j : ℂ) * c j)
    refine h.trans (Finset.sum_le_sum (fun j _ => ?_))
    rw [norm_mul]
    simp [Complex.norm_real]
  have hθ2 : ∑ j : Fin 3, ‖θ j‖ ^ 2 = ‖θ‖ ^ 2 := by
    rw [PiLp.norm_sq_eq_of_L2 (fun _ : Fin 3 => ℝ)]
  have hc2 : ∑ j : Fin 3, ‖c j‖ ^ 2 = ‖gradVec u x‖ ^ 2 := hc ▸ (norm_gradVec_sq u x).symm
  have h3 : ∑ j : Fin 3, ‖θ j‖ * ‖c j‖ ≤ ‖θ‖ * ‖gradVec u x‖ := by
    have hsq : (∑ j : Fin 3, ‖θ j‖ * ‖c j‖) ^ 2 ≤ (‖θ‖ * ‖gradVec u x‖) ^ 2 := by
      calc (∑ j : Fin 3, ‖θ j‖ * ‖c j‖) ^ 2
          ≤ (∑ j : Fin 3, ‖θ j‖ ^ 2) * (∑ j : Fin 3, ‖c j‖ ^ 2) :=
            Finset.sum_mul_sq_le_sq_mul_sq _ _ _
        _ = (‖θ‖ * ‖gradVec u x‖) ^ 2 := by rw [hθ2, hc2]; ring
    have hnn : 0 ≤ ∑ j : Fin 3, ‖θ j‖ * ‖c j‖ :=
      Finset.sum_nonneg (fun j _ => mul_nonneg (norm_nonneg _) (norm_nonneg _))
    have hprod : 0 ≤ ‖θ‖ * ‖gradVec u x‖ :=
      mul_nonneg (norm_nonneg _) (norm_nonneg _)
    nlinarith [hsq, hnn, hprod]
  calc ‖fderiv ℝ u x θ‖ = ‖∑ j : Fin 3, (θ j : ℂ) * c j‖ := by rw [h1]
    _ ≤ ∑ j : Fin 3, ‖θ j‖ * ‖c j‖ := h2
    _ ≤ ‖θ‖ * ‖gradVec u x‖ := h3

/-! ## Measurability and `L²` membership of the carrier -/

theorem continuous_gradComp {u : X → ℂ} (hu : ContDiff ℝ 1 u) (j : Fin 3) :
    Continuous (fun x => fderiv ℝ u x (EuclideanSpace.single j (1 : ℝ))) :=
  (hu.continuous_fderiv (by simp)).clm_apply continuous_const

theorem continuous_gradVec {u : X → ℂ} (hu : ContDiff ℝ 1 u) : Continuous (gradVec u) := by
  have h1 : Continuous (fun x : X => fun j : Fin 3 =>
      fderiv ℝ u x (EuclideanSpace.single j (1 : ℝ))) :=
    continuous_pi (fun j => continuous_gradComp hu j)
  have h2 : Continuous (fun c : Fin 3 → ℂ => (WithLp.toLp 2 c : EuclideanSpace ℂ (Fin 3))) :=
    (PiLp.continuousLinearEquiv 2 ℂ (fun _ : Fin 3 => ℂ)).symm.continuous
  exact h2.comp h1

theorem tsupport_gradComp_subset {u : X → ℂ} (j : Fin 3) :
    tsupport (fun x => fderiv ℝ u x (EuclideanSpace.single j (1 : ℝ))) ⊆ tsupport u :=
  tsupport_fderiv_apply_subset ℝ (EuclideanSpace.single j (1 : ℝ))

/-- The support of the gradient carrier sits inside the support of the function. -/
theorem tsupport_gradVec_subset {u : X → ℂ} : tsupport (gradVec u) ⊆ tsupport u := by
  refine closure_minimal ?_ (isClosed_tsupport _)
  intro x hx
  rw [Function.mem_support] at hx
  by_contra hxu
  apply hx
  have h0 : fderiv ℝ u x = 0 := fderiv_of_notMem_tsupport (𝕜 := ℝ) hxu
  apply WithLp.ofLp_injective 2
  funext j
  simp [gradVec_apply, h0]

theorem hasCompactSupport_gradComp {u : X → ℂ} (hc : HasCompactSupport u) (j : Fin 3) :
    HasCompactSupport (fun x => fderiv ℝ u x (EuclideanSpace.single j (1 : ℝ))) :=
  IsCompact.of_isClosed_subset hc (isClosed_tsupport _) (tsupport_gradComp_subset j)

theorem hasCompactSupport_gradVec {u : X → ℂ} (hc : HasCompactSupport u) :
    HasCompactSupport (gradVec u) :=
  IsCompact.of_isClosed_subset hc (isClosed_tsupport _) tsupport_gradVec_subset

theorem memLp_gradComp_volume {u : X → ℂ} (hu : ContDiff ℝ 1 u)
    (hc : HasCompactSupport u) (j : Fin 3) :
    MemLp (fun x => fderiv ℝ u x (EuclideanSpace.single j (1 : ℝ))) 2 (volume : Measure X) :=
  (continuous_gradComp hu j).memLp_of_hasCompactSupport (p := 2)
    (hasCompactSupport_gradComp hc j)

/-- **The gradient carrier of a core function is in `L²`.** -/
theorem memLp_gradVec_volume {u : X → ℂ} (hu : ContDiff ℝ 1 u) (hc : HasCompactSupport u) :
    MemLp (gradVec u) 2 (volume : Measure X) := by
  refine MemLp.of_eval_piLp (fun j => ?_)
  simpa [gradVec_apply] using memLp_gradComp_volume hu hc j

theorem SmoothShell.memLp_gradVec_volume {b : ℝ} (u : SmoothShell b) :
    MemLp (gradVec u.1) 2 (volume : Measure X) :=
  QW5.S14bT.memLp_gradVec_volume (u := u.1) (u.contDiff.of_le (by simp)) u.hasCompactSupport

theorem SmoothShell.memLp_gradVec {a b : ℝ} (u : SmoothShell b) :
    MemLp (gradVec u.1) 2 (shellMeasure a b) :=
  u.memLp_gradVec_volume.restrict _

theorem SmoothShell.memLp_gradComp {a b : ℝ} (u : SmoothShell b) (j : Fin 3) :
    MemLp (fun x => fderiv ℝ u.1 x (EuclideanSpace.single j (1 : ℝ))) 2 (shellMeasure a b) :=
  (QW5.S14bT.memLp_gradComp_volume (u := u.1) (u.contDiff.of_le (by simp)) u.hasCompactSupport j).restrict _

end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
