import Mathlib.MeasureTheory.Measure.Basic
import Mathlib.Tactic

open MeasureTheory
namespace ColdComposition

/-- Paired cold and baryonic labels may be arbitrarily reordered in radius.
    Only material within a slip distance of the boundary can change membership. -/
theorem radialSlip {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω)
    {c b : Ω → ℝ} {r ε : ℝ} (h : ∀ q, |c q - b q| ≤ ε) :
    μ {q | b q ≤ r-ε} ≤ μ {q | c q ≤ r} ∧ μ {q | c q ≤ r} ≤ μ {q | b q ≤ r+ε} := by
  constructor <;> apply measure_mono
  · intro q hq
    change b q ≤ r-ε at hq
    change c q ≤ r
    linarith [(abs_le.mp (h q)).2]
  · intro q hq
    change c q ≤ r at hq
    change b q ≤ r+ε
    linarith [(abs_le.mp (h q)).1]

/-- If the same material follows the same trajectory, the enclosed ratio
    holds at every radius, including folds. Measures count each label once. -/
theorem pairedMembership {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω)
    {c b : Ω → ℝ} (h : ∀ q, c q = b q) (r : ℝ) : μ {q | c q ≤ r} = μ {q | b q ≤ r} := by
  have he : c=b := funext h
  rw [he]

/-- The simple galaxy law and a constant cold-to-baryon stock ratio fix
    the baryonic surface acceleration wherever they hold together. -/
theorem compositionCriterion {B C A f : ℝ} (hb : 0 < B) (hc : C=f*B) :
    C*(C+B)=A*B ↔ A=f*(f+1)*B := by
  rw [hc]
  constructor
  · intro hl
    apply mul_right_cancel₀ hb.ne'
    nlinarith only [hl]
  · intro hl
    rw [hl]
    ring

/-- With the simple law at two radii where the same composition is present,
    the enclosed baryonic mass must scale as radius squared between them. -/
theorem twoRadii {B₁ B₂ r₁ r₂ a f : ℝ} (ha : a ≠ 0)
    (h₁ : a*r₁^2=f*(f+1)*B₁) (h₂ : a*r₂^2=f*(f+1)*B₂) :
    B₁*r₂^2=B₂*r₁^2 := by
  apply mul_left_cancel₀ ha
  linear_combination B₁*h₂ - B₂*h₁

/-- A compact target needing more than the cosmic multiple of all retained
    baryons requires at least the specified positive differential stock. -/
theorem missingBaryons {C B f M δ : ℝ} (hf : 0 < f) (hc : M ≤ C)
    (hm : M=f*(B+δ)) : δ ≤ C/f - B := by
  have h : B+δ ≤ C/f := (le_div_iff₀ hf).2 (by linarith [mul_comm f (B+δ)])
  linarith

#print axioms radialSlip
#print axioms pairedMembership
#print axioms compositionCriterion
#print axioms twoRadii
#print axioms missingBaryons
end ColdComposition
