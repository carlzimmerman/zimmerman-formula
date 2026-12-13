import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.MeasureTheory.Function.LpSpace.Indicator
import Mathlib.MeasureTheory.Measure.Haar.InnerProductSpace
import Mathlib.MeasureTheory.Constructions.HaarToSphere
import Mathlib.MeasureTheory.Measure.OpenPos
import Mathlib.MeasureTheory.Measure.Typeclasses.Finite
import Mathlib.Analysis.InnerProductSpace.PiL2
import ShellChain

/-!
# The graded shell: geometry, ambient non-triviality, and the SPINE3 defect exclusion

Lane QW4_S14B_DOMAIN, 2026-12-11.  Criteria `FROZEN_CRITERIA.md` (`185b18f8d6`).

This module owns checks C1--C4 of the lane's frozen criteria.  It constructs the graded
shell `{x : EuclideanSpace ℝ (Fin 3) | a < ‖x‖ ∧ ‖x‖ < b}` as a measurable set of positive,
finite volume, proves that its `L²` space is non-trivial, proves the defect exclusion that
the record's own SPINE3 `FormDomain` witness fails (a densely ranged bounded map cannot have
a trivial domain), and invokes the record's chain `SPINE4.S14b.chain_of_dense_form_domain`
with the shell's types and with `Nontrivial W` conjoined --- so the zero-space defect cannot
travel with the chain on this shell.

Every nonemptiness / dense-range / positive-volume hypothesis is printed in the theorem
statement, never in prose.  Standard axioms only; no unproved steps.

Lane words: PROVED (scope) for C1--C4.  No fitted quantity is quoted or pooled.
-/

noncomputable section

set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false

open ContinuousLinearMap MeasureTheory Metric Set
open scoped ENNReal ComplexOrder

namespace QW4.S14B

local notation "X" => EuclideanSpace ℝ (Fin 3)

/-- The graded (annular) shell of radii `a < b` in three-dimensional Euclidean space. -/
def gradedShell (a b : ℝ) : Set X := {x : X | a < ‖x‖ ∧ ‖x‖ < b}

/-- The restricted Lebesgue measure on the graded shell. -/
def shellMeasure (a b : ℝ) : Measure X := volume.restrict (gradedShell a b)

/-! ## C1: shell geometry -/

/-- The graded shell is open (its defining inequalities are strict). -/
theorem gradedShell_isOpen (a b : ℝ) : IsOpen (gradedShell a b) := by
  have h : gradedShell a b = (fun x : X => ‖x‖) ⁻¹' Ioo a b := rfl
  rw [h]
  exact isOpen_Ioo.preimage continuous_norm

/-- **C1(i)**: the graded shell is non-empty for `0 < a < b`, with an explicit witness:
`((a+b)/2) • single 0 1`, whose norm is `(a+b)/2`. -/
theorem gradedShell_nonempty {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    (gradedShell a b).Nonempty := by
  refine ⟨((a + b) / 2 : ℝ) • EuclideanSpace.single (0 : Fin 3) (1 : ℝ), ?_⟩
  have hnorm : ‖((a + b) / 2 : ℝ) • EuclideanSpace.single (0 : Fin 3) (1 : ℝ)‖ =
      (a + b) / 2 := by
    rw [norm_smul, PiLp.norm_single, norm_one, mul_one, Real.norm_eq_abs]
    exact abs_of_pos (by linarith)
  simp only [gradedShell, mem_ofPred_eq, hnorm]
  constructor <;> linarith

/-- **C1(ii)**: the graded shell is Borel measurable. -/
theorem gradedShell_measurable (a b : ℝ) : MeasurableSet (gradedShell a b) := by
  have h : gradedShell a b = {x : X | a < ‖x‖} ∩ {x : X | ‖x‖ < b} := rfl
  rw [h]
  exact (measurableSet_lt measurable_const continuous_norm.measurable).inter
    (measurableSet_lt continuous_norm.measurable measurable_const)

/-- The shell contains a ball around each of its points (openness, quantitatively). -/
theorem gradedShell_ball_subset {a b : ℝ} {x : X} (hx : x ∈ gradedShell a b) :
    ∃ ε : ℝ, 0 < ε ∧ ball x ε ⊆ gradedShell a b :=
  Metric.isOpen_iff.mp (gradedShell_isOpen a b) x hx

/-- **C1(iii), lower half**: the shell's Lebesgue volume is strictly positive. -/
theorem gradedShell_measure_pos {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    0 < volume (gradedShell a b) := by
  obtain ⟨x, hx⟩ := gradedShell_nonempty ha hab
  obtain ⟨ε, hε, hball⟩ := gradedShell_ball_subset hx
  exact lt_of_lt_of_le (Metric.measure_ball_pos volume x hε) (measure_mono hball)

/-- **C1(iii), upper half**: the shell's Lebesgue volume is finite (it sits in a ball of
radius `b`). -/
theorem gradedShell_measure_lt_top (a b : ℝ) : volume (gradedShell a b) < ∞ := by
  have hsub : gradedShell a b ⊆ ball (0 : X) b := by
    intro x hx
    simpa [dist_zero_right] using hx.2
  exact lt_of_le_of_lt (measure_mono hsub) measure_ball_lt_top

/-- The shell's restricted measure is non-zero on `univ`. -/
theorem gradedShell_restrict_univ_pos {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    0 < (shellMeasure a b) univ := by
  rw [shellMeasure, Measure.restrict_apply_univ]
  exact gradedShell_measure_pos ha hab

/-- The shell's restricted measure is finite on `univ`. -/
theorem gradedShell_restrict_univ_ne_top (a b : ℝ) :
    (shellMeasure a b) univ ≠ ∞ := by
  rw [shellMeasure, Measure.restrict_apply_univ]
  exact (gradedShell_measure_lt_top a b).ne

/-! ## C2: ambient non-triviality of the shell's `L²` space -/

/-- **C2**: `L²(μ)` on the shell is non-trivial: the indicator of the whole shell is a
non-zero `L²` class, because the shell has positive measure. -/
theorem gradedShell_Lp_nontrivial {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    Nontrivial (Lp ℂ 2 (shellMeasure a b)) := by
  have hpos : 0 < (shellMeasure a b) univ := gradedShell_restrict_univ_pos ha hab
  have hμtop : (shellMeasure a b) univ ≠ ∞ := gradedShell_restrict_univ_ne_top a b
  refine ⟨indicatorConstLp (α := X) (μ := shellMeasure a b) 2 MeasurableSet.univ hμtop
    (1 : ℂ), 0, ?_⟩
  intro h
  have h' : indicatorConstLp (α := X) (μ := shellMeasure a b) 2 MeasurableSet.univ hμtop
      (1 : ℂ) =
      indicatorConstLp (α := X) (μ := shellMeasure a b) 2 MeasurableSet.empty
        (by simp) (1 : ℂ) := by
    rw [h, indicatorConstLp_empty]
  have hae : (Set.univ : Set X) =ᵐ[(shellMeasure a b)] (∅ : Set X) :=
    (indicatorConstLp_inj (α := X) (μ := shellMeasure a b) (p := 2) MeasurableSet.univ
      hμtop MeasurableSet.empty (by simp) one_ne_zero).mp h'
  have hzero : (shellMeasure a b) univ = 0 := ae_eq_empty.mp hae
  exact hpos.ne' hzero

/-! ## C3: the SPINE3 defect exclusion -/

/-- **C3**: a bounded linear map with dense range from a Hilbert space onto a non-trivial
Hilbert space forces the domain to be non-trivial.  Equivalently, a trivial domain admits
no densely ranged bounded map into a non-trivial target: the zero-space supply cannot
satisfy the chain's hypotheses.  Hypotheses printed; nothing is assumed in prose. -/
theorem defect_exclusion {W E : Type*}
    [NormedAddCommGroup W] [InnerProductSpace ℂ W] [CompleteSpace W]
    [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    (J : W →L[ℂ] E) (hd : DenseRange J) (hE : Nontrivial E) : Nontrivial W := by
  by_contra hW
  rw [not_nontrivial_iff_subsingleton] at hW
  have hJ : J = 0 := by
    ext w
    have hw : w = 0 := Subsingleton.elim w 0
    rw [hw]
    simp
  have hrange : Set.range J = {0} := by
    rw [hJ]
    simp
  have hzero : ∀ y : E, y = 0 := by
    intro y
    have hy : y ∈ closure (Set.range J) := hd y
    rw [hrange, closure_singleton] at hy
    simpa using hy
  have hsub : Subsingleton E := ⟨fun x y => by rw [hzero x, hzero y]⟩
  exact (not_subsingleton_iff_nontrivial.mpr hE) hsub

/-- **C3, corollary**: no densely ranged bounded map can start at the zero space and land in
a non-trivial Hilbert space.  Printed form of the SPINE3 `FormDomain` defect exclusion. -/
theorem zero_space_no_dense_range {E : Type*}
    [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    (hE : Nontrivial E) :
    ¬ ∃ J : EuclideanSpace ℂ (Fin 0) →L[ℂ] E, DenseRange J := by
  rintro ⟨J, hd⟩
  have hnt : Nontrivial (EuclideanSpace ℂ (Fin 0)) := defect_exclusion J hd hE
  have hsub : Subsingleton (EuclideanSpace ℂ (Fin 0)) :=
    ⟨fun x y => by
      ext i
      exact Fin.elim0 i⟩
  exact (not_subsingleton_iff_nontrivial.mpr hnt) hsub

/-- **C3, shell form**: the zero-space supply cannot satisfy the chain's structural
hypotheses (injective `J` with dense range) on the graded shell, because the shell's `L²`
space is non-trivial (C2).  Every hypothesis is printed. -/
theorem zero_space_not_chain_on_shell {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    ¬ ∃ (Gr : EuclideanSpace ℂ (Fin 0) →ₗᵢ[ℂ]
          Lp (EuclideanSpace ℂ (Fin 3)) 2 (shellMeasure a b))
        (J : EuclideanSpace ℂ (Fin 0) →L[ℂ] Lp ℂ 2 (shellMeasure a b)),
        Function.Injective J ∧ DenseRange J := by
  rintro ⟨Gr, J, hi, hd⟩
  exact zero_space_no_dense_range (gradedShell_Lp_nontrivial ha hab) ⟨J, hd⟩

/-! ## C4: the record's chain on the shell, with the defect exclusion attached -/

/-- **C4**: `SPINE4.S14b.chain_of_dense_form_domain` invoked with the shell's types.  All
structural hypotheses are printed (`W` Hilbert, `Gr` a linear isometry into the gradient
`L²`, `J` bounded, injective, densely ranged), and the conclusion is conjoined with
`Nontrivial W`, which C3 forces from C2.  The zero-space defect therefore cannot travel
with the record's own chain on this shell. -/
theorem shell_chain_with_nontrivial {a b : ℝ} (ha : 0 < a) (hab : a < b)
    {W : Type*} [NormedAddCommGroup W] [InnerProductSpace ℂ W] [CompleteSpace W]
    (Gr : W →ₗᵢ[ℂ] Lp (EuclideanSpace ℂ (Fin 3)) 2 (shellMeasure a b))
    (J : W →L[ℂ] Lp ℂ 2 (shellMeasure a b)) (hi : Function.Injective J) (hd : DenseRange J)
    (M : X → (EuclideanSpace ℂ (Fin 3)) →L[ℂ] (EuclideanSpace ℂ (Fin 3)))
    (hm : AEStronglyMeasurable M (shellMeasure a b))
    {C δ K c₀ : ℝ} (hC : ∀ᵐ x ∂(shellMeasure a b), ‖M x‖ ≤ C) (hδ : 0 < δ) (hK : 0 < K)
    (hlo : ∀ᵐ x ∂(shellMeasure a b),
      (δ : ℂ) • (1 : (EuclideanSpace ℂ (Fin 3)) →L[ℂ] (EuclideanSpace ℂ (Fin 3))) ≤ M x)
    (hhi : ∀ᵐ x ∂(shellMeasure a b),
      M x ≤ ((K⁻¹ : ℝ) : ℂ) •
        (1 : (EuclideanSpace ℂ (Fin 3)) →L[ℂ] (EuclideanSpace ℂ (Fin 3))))
    (G : Lp ℂ 2 (shellMeasure a b) →L[ℂ] Lp ℂ 2 (shellMeasure a b))
    (hG : (c₀ : ℂ) • (1 : Lp ℂ 2 (shellMeasure a b) →L[ℂ] Lp ℂ 2 (shellMeasure a b)) ≤ G) :
    (∃ T : (W →L[ℂ] W)ˣ,
      IsSelfAdjoint (SPINE4.S14b.operator J T) ∧
      IsSelfAdjoint (SPINE4.S14b.operator J 1) ∧
      (∀ x f : Lp ℂ 2 (shellMeasure a b), (x, f) ∈ (SPINE4.S14b.operator J T).graph ↔
        ∃ u : W, J u = x ∧ ∀ v : W,
          (∫ a, inner ℂ (M a ((Gr u) a)) ((Gr v) a) ∂(shellMeasure a b))
            = inner ℂ f (J v)) ∧
      (∀ x f : Lp ℂ 2 (shellMeasure a b), (x, f) ∈ (SPINE4.S14b.operator J 1).graph ↔
        ∃ u : W, J u = x ∧ ∀ v : W,
          (∫ a, inner ℂ ((Gr u) a) ((Gr v) a) ∂(shellMeasure a b)) = inner ℂ f (J v)) ∧
      G ≤ SPINE4.S14b.weakInverse J T - (K : ℂ) • SPINE4.S14b.weakInverse J 1 + G ∧
      (c₀ : ℂ) • (1 : Lp ℂ 2 (shellMeasure a b) →L[ℂ] Lp ℂ 2 (shellMeasure a b)) ≤
        SPINE4.S14b.weakInverse J T - (K : ℂ) • SPINE4.S14b.weakInverse J 1 + G) ∧
    Nontrivial W := by
  have hchain := SPINE4.S14b.chain_of_dense_form_domain (μ := shellMeasure a b)
    (α := X) (F := EuclideanSpace ℂ (Fin 3)) Gr J hi hd M hm hC hδ hK hlo hhi G hG
  exact ⟨hchain, defect_exclusion J hd (gradedShell_Lp_nontrivial ha hab)⟩

end QW4.S14B

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
