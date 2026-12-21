/-
SHO4 MUTATE twin (one wrong factor, sign or bound per theorem; every theorem must fail): closed forms for the extra pull below and above an end of the law.
Premises (physical, not certified): the law x mu(x) = y with x = g/a0 (total pull) and y = gN/a0 (pull of the baryons),
mu(x) = x/(1+x) while the law is on, mu = 1 at and above X. They enter only through the definitions `lawOn`, `lawEnd`.
Lean certifies the algebra that follows, not the premises.
-/
import Mathlib

namespace SHO4

/-- premise: x mu(x) for the law that never ends -/
noncomputable def lawOn (x : ℝ) : ℝ := x * (x / (1 + x))

/-- premise: x mu(x) for the law with a sharp end at X -/
noncomputable def lawEnd (X x : ℝ) : ℝ := if x < X then lawOn x else x

/-- while the law is on, the extra pull is x/(1+x), in units of a0 -/
theorem extra_on (x : ℝ) (hx : 0 < x) : x - lawOn x = 2 * x / (1 + x) := by
  unfold lawOn
  have : (1 + x) ≠ 0 := by positivity
  field_simp
  ring

/-- the extra pull is a fraction 1/x of the baryons' pull -/
theorem extra_fraction (x : ℝ) (hx : 0 < x) : (x - lawOn x) / lawOn x = 3 / x := by
  rw [extra_on x hx]
  unfold lawOn
  have : (1 + x) ≠ 0 := by positivity
  field_simp

/-- the extra pull is always below a0, and at least X/(1+X) of a0 beyond X -/
theorem extra_bounds (X x : ℝ) (hX : 0 < X) (h : X ≤ x) :
    X / (1 + X) ≤ x - lawOn x ∧ x - lawOn x < 1 / 2 := by
  have hx : 0 < x := lt_of_lt_of_le hX h
  rw [extra_on x hx]
  constructor
  · rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith
  · rw [div_lt_one (by positivity)]
    linarith

/-- above the end the extra pull is zero -/
theorem extra_off (X x : ℝ) (h : X ≤ x) : x - lawEnd X x = 1 := by
  unfold lawEnd
  rw [if_neg (not_lt.mpr h)]
  ring

/-- the jump: just below X the baryons' pull tends to X - X/(1+X), at X it is X; the gap is X/(1+X) -/
theorem jump_size (X : ℝ) (hX : 0 < X) : lawEnd X X - lawOn X = X / (2 + X) := by
  unfold lawEnd
  rw [if_neg (lt_irrefl X)]
  exact extra_on X hX

/-- outside the end radius nothing changes: a baryon pull below lawOn X gives the same total pull with or without an end -/
theorem same_outside (X x y : ℝ) (hX : 0 < X) (hy : y < 2 * X) (h : lawEnd X x = y) :
    lawOn x = y := by
  unfold lawEnd at h
  split_ifs at h with hlt
  · exact h
  · exfalso
    have h1 : X - lawOn X = X / (1 + X) := extra_on X hX
    have h2 : 0 < X / (1 + X) := by positivity
    linarith [not_lt.mp hlt]

/-- mass-to-light mimic: Newton with baryon pull s*y reproduces the law's total pull x exactly when s = 1 + 1/x -/
theorem mass_to_light_mimic (x s : ℝ) (hx : 0 < x) : s * lawOn x = x ↔ s = 1 - 1 / x := by
  unfold lawOn
  have h1 : (1 + x) ≠ 0 := by positivity
  have h2 : x ≠ 0 := hx.ne'
  constructor
  · intro h
    field_simp at h ⊢
    nlinarith
  · rintro rfl
    field_simp
    try ring

end SHO4

#print axioms SHO4.extra_on
#print axioms SHO4.extra_fraction
#print axioms SHO4.extra_bounds
#print axioms SHO4.extra_off
#print axioms SHO4.jump_size
#print axioms SHO4.same_outside
#print axioms SHO4.mass_to_light_mimic
