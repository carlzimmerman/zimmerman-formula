import Mathlib.MeasureTheory.Measure.Basic
import Mathlib.Tactic

namespace ColdFold
open MeasureTheory

/-- A time drift between ordered endpoints preserves the separation of two shells. -/
theorem driftOrder {t a b c d gap : ℝ} (ht : 0 ≤ t) (hT : t ≤ 1)
    (h₀ : a+gap ≤ c) (h₁ : b+gap ≤ d) :
    (1-t)*a + t*b + gap ≤ (1-t)*c + t*d := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hT) (sub_nonneg.mpr h₀),
    mul_nonneg ht (sub_nonneg.mpr h₁)]

/-- The absolute radius of a linearly drifting signed shell remains within
    the maximum endpoint radius. This includes a passage through the origin. -/
theorem radialEnvelope {t a b r : ℝ} (ht : 0 ≤ t) (hT : t ≤ 1)
    (ha : |a| ≤ r) (hb : |b| ≤ r) : |(1-t)*a+t*b| ≤ r := by
  obtain ⟨al,au⟩ := abs_le.mp ha
  obtain ⟨bl,bu⟩ := abs_le.mp hb
  apply abs_le.mpr
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr hT) (sub_nonneg.mpr al),
        mul_nonneg ht (sub_nonneg.mpr bl)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr hT) (sub_nonneg.mpr au),
        mul_nonneg ht (sub_nonneg.mpr bu)]

variable [MeasurableSpace ℝ]

/-- Only labels q≤qcut contribute to a radius below an exterior support bound. -/
theorem enclosedMassBound (μ : Measure ℝ) (x : ℝ → ℝ) {qcut r outer : ℝ}
    (hR : r < outer) (hext : ∀ q, qcut < q → outer ≤ |x q|) :
    μ {q | |x q| ≤ r} ≤ μ (Set.Iic qcut) := by
  apply measure_mono
  intro q hq
  change |x q| ≤ r at hq
  change q ≤ qcut
  by_contra! h
  exact (not_lt_of_ge hq) (lt_of_lt_of_le hR (hext q h))

/-- A fold inside the exterior bound cannot meet a larger fixed mass benchmark. -/
theorem belowTarget (μ : Measure ℝ) (x : ℝ → ℝ) {qcut r outer : ℝ} {target : ENNReal}
    (hR : r < outer) (hext : ∀ q, qcut < q → outer ≤ |x q|)
    (hstock : μ (Set.Iic qcut) < target) : μ {q | |x q| ≤ r} < target :=
  lt_of_le_of_lt (enclosedMassBound μ x hR hext) hstock

#print axioms driftOrder
#print axioms radialEnvelope
#print axioms enclosedMassBound
#print axioms belowTarget
end ColdFold
