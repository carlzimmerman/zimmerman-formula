import Mathlib
/-!
RSM1_MUTATE: a planted false twin. It claims R2 with the span L in place of 2 L. It must FAIL to compile.
kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/

namespace RSM1_MUTATE

variable {g gN a0 c L : ℝ}

/-- FALSE twin of R2: span L instead of 2 L. -/
theorem R2_span_L (hg : 0 < g) (hc : 0 < c) (hL : 0 < L)
    (ha : a0 = c ^ 2 / (2 * L)) (hlaw : gN = g ^ 2 / (a0 + g)) :
    c ^ 2 / (g - gN) = c ^ 2 / g + L := by
  subst ha; subst hlaw
  have hg' : g ≠ 0 := hg.ne'
  have hL' : L ≠ 0 := hL.ne'
  have hc' : c ≠ 0 := hc.ne'
  have h2 : (c ^ 2 / (2 * L) + g) ≠ 0 := by positivity
  field_simp
  ring

end RSM1_MUTATE
