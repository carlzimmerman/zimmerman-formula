import Mathlib

namespace PureShock

/-- The normal momentum and squared specific-energy jump conditions imply
the Taub relation. Here X=h/n and j2 is the square of the normal charge flux. -/
theorem flux_jump_implies_taub (p₁ p₂ h₁ h₂ X₁ X₂ j2 : ℝ)
    (hm : j2*X₁ + p₁ = j2*X₂ + p₂)
    (he : h₁^2 + j2*X₁^2 = h₂^2 + j2*X₂^2) :
    h₂^2-h₁^2 = (p₂-p₁)*(X₂+X₁) := by
  linear_combination (X₂+X₁)*hm - he

/-- DBI trace parameters have x²+y²=1. This factors the mismatch
between the Taub relation's two sides after cancelling positive constants. -/
theorem dbi_taub_factor (q x₁ x₂ y₁ y₂ : ℝ) (hx₁ : 0 < x₁) (hx₂ : 0 < x₂)
    (hc₁ : x₁^2+y₁^2=1) (hc₂ : x₂^2+y₂^2=1) :
    (x₁+x₂)*(x₁*x₂) *
      ((1+q*x₂)^2-(1+q*x₁)^2 -
        q*(y₁-y₂)*(y₁/x₁+y₂/x₂+q*(y₁+y₂))) =
    q*(y₁-y₂)*(x₁-x₂)*(y₁*x₂-y₂*x₁) := by
  have he : x₁*x₂*(y₁/x₁+y₂/x₂+q*(y₁+y₂)) =
      y₁*x₂+y₂*x₁+x₁*x₂*q*(y₁+y₂) := by
    field_simp
  linear_combination -x₁*x₂*q*(x₁*q+x₂*q+2)*(hc₁-hc₂) -
    (x₁+x₂)*q*(y₁-y₂)*he

/-- Distinct ordered positive pure DBI densities have x₂>x₁ and y₂<y₁.
They cannot satisfy the conservative shock relation. -/
theorem dbi_strict_jump (q x₁ x₂ y₁ y₂ : ℝ) (hq : 0 < q)
    (hx₁ : 0 < x₁) (hx : x₁ < x₂) (hy₂ : 0 < y₂) (hy : y₂ < y₁)
    (hc₁ : x₁^2+y₁^2=1) (hc₂ : x₂^2+y₂^2=1) :
    (1+q*x₂)^2-(1+q*x₁)^2 <
        q*(y₁-y₂)*(y₁/x₁+y₂/x₂+q*(y₁+y₂)) := by
  have hprod : y₂*x₁ < y₁*x₂ := by
    exact mul_lt_mul_of_pos_right hy hx₁ |>.trans (mul_lt_mul_of_pos_left hx (hy₂.trans hy))
  have hn := dbi_taub_factor q x₁ x₂ y₁ y₂ hx₁ (hx₁.trans hx) hc₁ hc₂
  have hf : q*(y₁-y₂)*(x₁-x₂)*(y₁*x₂-y₂*x₁) < 0 :=
    mul_neg_of_neg_of_pos
      (mul_neg_of_pos_of_neg (mul_pos hq (sub_pos.mpr hy)) (sub_neg.mpr hx))
      (sub_pos.mpr hprod)
  rw [← hn] at hf
  have hx₂ : 0 < x₂ := hx₁.trans hx
  exact sub_neg.mp (neg_of_mul_neg_right hf (by positivity))

#print axioms flux_jump_implies_taub
#print axioms dbi_taub_factor
#print axioms dbi_strict_jump

end PureShock
