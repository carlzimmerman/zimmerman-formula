import Mathlib
/-!
RSM1: the rigid-span (Rindler) reading of the record's law, as real-number identities.

The law is a HYPOTHESIS (gN = g^2 / (a0 + g)); premise A (a0 = c^2 / (2 L)) is a HYPOTHESIS. Nothing here says
nature obeys either. These theorems show only that, given both, the law is the same statement as
R1 (gN = g - g / (1 + 2 L g / c^2)) and R2 (c^2 / gd = c^2 / g + 2 L), with R3, R4; and R6 (span = L / kappa,
span = 2 L iff kappa = 1/2). An exact restatement is not a derivation.
No `sorry`, no `axiom`, no `admit`, no `native_decide`.
kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/

namespace RSM1

variable {g gN a0 c L : ℝ}

/-- R1: the law with a0 = c^2/(2L) is g_N = g - g / (1 + 2 L g / c^2). -/
theorem R1 (hg : 0 < g) (hc : 0 < c) (hL : 0 < L)
    (ha : a0 = c ^ 2 / (2 * L)) (hlaw : gN = g ^ 2 / (a0 + g)) :
    gN = g - g / (1 + 2 * L * g / c ^ 2) := by
  subst ha; subst hlaw
  have hc2 : c ^ 2 ≠ 0 := by positivity
  have h1 : (1 + 2 * L * g / c ^ 2) ≠ 0 := by positivity
  have h2 : (c ^ 2 / (2 * L) + g) ≠ 0 := by positivity
  field_simp
  ring

/-- R3: g g_d = a0 g_N. -/
theorem R3 (hg : 0 < g) (ha0 : 0 < a0) (hlaw : gN = g ^ 2 / (a0 + g)) :
    g * (g - gN) = a0 * gN := by
  subst hlaw
  have h2 : (a0 + g) ≠ 0 := by positivity
  field_simp
  ring

/-- R4: g_d = a0 g / (g + a0). -/
theorem R4 (hg : 0 < g) (ha0 : 0 < a0) (hlaw : gN = g ^ 2 / (a0 + g)) :
    g - gN = a0 * g / (g + a0) := by
  subst hlaw
  have h2 : (a0 + g) ≠ 0 := by positivity
  have h3 : (g + a0) ≠ 0 := by positivity
  field_simp
  ring

/-- R4 bound: 0 < g_d < a0. -/
theorem R4_bound (hg : 0 < g) (ha0 : 0 < a0) (hlaw : gN = g ^ 2 / (a0 + g)) :
    0 < g - gN ∧ g - gN < a0 := by
  rw [R4 hg ha0 hlaw]
  have h3 : 0 < g + a0 := by positivity
  constructor
  · positivity
  · rw [div_lt_iff₀ h3]; nlinarith

/-- R2: c^2 / g_d = c^2 / g + 2 L (the Rindler horizon distances add). -/
theorem R2 (hg : 0 < g) (hc : 0 < c) (hL : 0 < L)
    (ha : a0 = c ^ 2 / (2 * L)) (hlaw : gN = g ^ 2 / (a0 + g)) :
    c ^ 2 / (g - gN) = c ^ 2 / g + 2 * L := by
  have ha0 : 0 < a0 := by rw [ha]; positivity
  rw [R4 hg ha0 hlaw, ha]
  have hg' : g ≠ 0 := hg.ne'
  have hL' : L ≠ 0 := hL.ne'
  have hc' : c ≠ 0 := hc.ne'
  have h3 : (g + c ^ 2 / (2 * L)) ≠ 0 := by positivity
  field_simp
  ring

/-- R6: with a0 = kappa c^2 / L, the span c^2 / a0 is L / kappa. -/
theorem R6_span {κ : ℝ} (hk : 0 < κ) (hc : 0 < c) (hL : 0 < L) (ha : a0 = κ * c ^ 2 / L) :
    c ^ 2 / a0 = L / κ := by
  subst ha
  have : c ^ 2 ≠ 0 := by positivity
  field_simp

/-- R6: span = 2 L iff kappa = 1/2. -/
theorem R6_half {κ : ℝ} (hk : 0 < κ) (hc : 0 < c) (hL : 0 < L) (ha : a0 = κ * c ^ 2 / L) :
    c ^ 2 / a0 = 2 * L ↔ κ = 1 / 2 := by
  rw [R6_span hk hc hL ha]
  constructor
  · intro h
    field_simp at h
    nlinarith
  · intro h; subst h; field_simp

end RSM1

#print axioms RSM1.R1
#print axioms RSM1.R2
#print axioms RSM1.R3
#print axioms RSM1.R4_bound
#print axioms RSM1.R6_half
