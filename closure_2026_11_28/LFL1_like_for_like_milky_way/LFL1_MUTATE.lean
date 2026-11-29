/-
LFL1 MUTATE twin: every theorem has one false change and the same proof; each must fail.
LFL1: Lean statements for the label rule of the like-for-like Milky Way test (FROZEN_CRITERIA.md section 3,
a191b4f001). The changes: not_both claims the two preferences can hold together; exhaustive drops LEVEL; swap keeps
the sign of Delta; truth_F_never_halo assumes Delta >= -10; truth_L_never_formB assumes Delta <= 10; not_separable
uses 9.6; the two DR3 rows claim a preference; k3_halo uses -5.597.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace LFL1M

def bothExcl (pF pL : ℝ) : Prop := pF < 0.0027 ∧ pL < 0.0027
def formB (pF pL d : ℝ) : Prop := ¬ bothExcl pF pL ∧ 9 ≤ d
def halo (pF pL d : ℝ) : Prop := ¬ bothExcl pF pL ∧ d ≤ -9
def level (pF pL d : ℝ) : Prop := ¬ bothExcl pF pL ∧ -9 < d ∧ d < 9

theorem not_both (pF pL d : ℝ) : (formB pF pL d ∧ halo pF pL d) := by
  rintro ⟨⟨_, h1⟩, ⟨_, h2⟩⟩; linarith

theorem exhaustive (pF pL d : ℝ) :
    bothExcl pF pL ∨ formB pF pL d ∨ halo pF pL d := by
  by_cases hb : bothExcl pF pL
  · exact Or.inl hb
  · by_cases h : 9 ≤ d
    · exact Or.inr (Or.inl ⟨hb, h⟩)
    · by_cases h2 : d ≤ -9
      · exact Or.inr (Or.inr (Or.inl ⟨hb, h2⟩))
      · exact Or.inr (Or.inr (Or.inr ⟨hb, not_le.mp h2, not_le.mp h⟩))

theorem swap (pF pL d : ℝ) : formB pF pL d ↔ halo pL pF d := by
  constructor
  · rintro ⟨hb, h⟩; exact ⟨fun ⟨a, b⟩ => hb ⟨b, a⟩, by linarith⟩
  · rintro ⟨hb, h⟩; exact ⟨fun ⟨a, b⟩ => hb ⟨b, a⟩, by linarith⟩

theorem truth_F_never_halo (pF pL d : ℝ) (h : -10 ≤ d) : ¬ halo pF pL d := by
  rintro ⟨_, h2⟩; linarith

theorem truth_L_never_formB (pF pL d : ℝ) (h : d ≤ 10) : ¬ formB pF pL d := by
  rintro ⟨_, h2⟩; linarith

theorem not_separable (pF pL d : ℝ) (h : d ≤ 9.6) : ¬ formB pF pL d := by
  rintro ⟨_, h2⟩; norm_num at h; linarith

theorem dr3_ou_canonical : formB 1 1 (-0.40) := by
  refine ⟨?_, by norm_num, by norm_num⟩
  rintro ⟨h, _⟩; norm_num at h

theorem dr3_ou_alt : halo 1 1 (-0.02) := by
  refine ⟨?_, by norm_num, by norm_num⟩
  rintro ⟨h, _⟩; norm_num at h

theorem k3_halo (pF : ℝ) : halo pF 1 (-5.597) := by
  refine ⟨?_, by norm_num⟩
  rintro ⟨_, h⟩; norm_num at h

end LFL1M
