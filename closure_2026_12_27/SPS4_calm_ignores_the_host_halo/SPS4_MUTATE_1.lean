import SPS4_Main
open scoped RealInnerProductSpace
namespace SPS4
/-- M1: the proof of StmtHealth offered to gamma >= 1/eps -/
theorem m1 : StmtM1 := by
  intro ε γ
  constructor
  · intro H
    exact (health ε γ).mp H
  · rintro ⟨hp, hg⟩ x1 x2 x3
    have key : qf ε γ x1 x2 x3 =
        (x1 + x2 + x3) ^ 2 + ε * (x2 - x3 / ε) ^ 2 + (γ - 1 - 1 / ε) * x3 ^ 2 := by
      unfold qf; field_simp; ring
    rw [key]
    have h1 : 0 ≤ γ - 1 - 1 / ε := by linarith
    positivity
end SPS4
