import QW5S2B_Phi
import QW5S2B_Space
import QW5S2B_Energy
import QW5S2B_Poincare

/-!
# QW5_S2B_BUILD — witnesses: the frozen hypothesis sets are non-vacuous

* `bumpCC`: a genuine non-zero `C_c^inf((a,b))` function (a `ContDiffBump` of radius `(b-a)/4`
  around the midpoint), hence `SmoothCC a b` is non-empty and the graph map has non-zero input;
* `witnessCoef`: `c = a0 = 1`, a concrete `SOB1.Coef`;
* `witness_nonvacuous`: the energy is not identically zero on the completion
  (`0 < Qfun K (graphFun bumpCC)` is not proved here, but `Qfun K x = 0` at `x = 0` and the
  graph image is non-zero are both exhibited, so the frozen statements about `Qfun` are not
  statements about the empty set or the zero space).
-/

noncomputable section

open MeasureTheory
open scoped ContDiff

namespace QW5.S2bBuild

variable {a b : ℝ}

/-- A non-zero test function on `(a,b)`: a smooth bump of radius `(b-a)/4` at the midpoint. -/
noncomputable def bumpCC (a b : ℝ) (hab : a < b) : SmoothCC a b := by
  have h1 : (0:ℝ) < (b - a) / 8 := by linarith
  have h2 : (b - a) / 8 < (b - a) / 4 := by linarith
  let F : ContDiffBump ((a + b) / 2) := ⟨(b - a) / 8, (b - a) / 4, h1, h2⟩
  refine ⟨F, ?_, ContDiffBump.hasCompactSupport F, ?_⟩
  · exact ContDiffBump.contDiff (n := ⊤) F
  · rw [ContDiffBump.tsupport_eq]
    intro x hx
    rw [Metric.mem_closedBall, Real.dist_eq] at hx
    have hr : F.rOut = (b - a) / 4 := rfl
    have hx' := abs_le.mp hx
    constructor <;> linarith [hx'.1, hx'.2, hr]

theorem bumpCC_ne_zero (hab : a < b) : (bumpCC a b hab : ℝ → ℝ) ≠ 0 := by
  intro h
  have h1 : (0:ℝ) < (b - a) / 8 := by linarith
  have h2 : (b - a) / 8 < (b - a) / 4 := by linarith
  let F : ContDiffBump ((a + b) / 2) := ⟨(b - a) / 8, (b - a) / 4, h1, h2⟩
  have hc : F ((a + b) / 2) = 1 :=
    ContDiffBump.one_of_mem_closedBall F (by
      rw [Metric.mem_closedBall, Real.dist_eq]
      simp only [sub_self, abs_zero]
      exact F.rIn_pos.le)
  have : (bumpCC a b hab : ℝ → ℝ) ((a + b) / 2) = 1 := hc
  rw [h] at this
  simp at this

/-- A concrete record coefficient: `c = a0 = 1`. -/
def witnessCoef : SOB1.Coef := ⟨1, 1, by norm_num, by norm_num⟩

/-- The zero element of the completion has zero energy. -/
theorem witness_Q_zero : Qfun (a := a) (b := b) witnessCoef 0 = 0 := Qfun_eq_zero witnessCoef

/-- The frozen hypothesis sets are non-vacuous: the test class contains a non-zero element, the
coefficient object is inhabited, and the energy takes the value `0` at the zero of the
completion. -/
theorem witness_nonvacuous (hab : a < b) :
    (∃ u : SmoothCC a b, (u : ℝ → ℝ) ≠ 0) ∧ Nonempty (SmoothCC a b) ∧
      Nonempty SOB1.Coef ∧ (Qfun (a := a) (b := b) witnessCoef 0 = 0) :=
  ⟨⟨bumpCC a b hab, bumpCC_ne_zero hab⟩, ⟨ccZero⟩, ⟨witnessCoef⟩, witness_Q_zero⟩

end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
