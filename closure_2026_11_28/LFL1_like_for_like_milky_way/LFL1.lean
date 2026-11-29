/-
LFL1: Lean statements for the label rule of the like-for-like Milky Way test (FROZEN_CRITERIA.md section 3,
a191b4f001). They certify the logic of the rule and the arithmetic of the printed numbers, not the physics and not
the data. d is Delta = chi2 of the predicted halo minus chi2 of form B.

  not_both            : FORM B PREFERRED and PREDICTED HALO PREFERRED never hold together.
  exhaustive          : one of the four labels always holds.
  swap                : exchanging the two models and the sign of Delta exchanges the two preferences (the rule is
                        the same for both sides).
  truth_F_never_halo  : when form B fits exactly (Delta >= 0) the halo is never preferred (check K3).
  truth_L_never_formB : when the halo fits exactly (Delta <= 0) form B is never preferred (check K3).
  not_separable       : a Delta of at most 6.6, the largest the canonical truth reaches as the error goes to zero,
                        never names form B.
  dr3_ou_canonical, dr3_ou_alt : the DR3 rehearsal's Delta (-0.40, -0.02) with p = 1 on both sides reads LEVEL.
  k3_halo             : the K3 number -55.97 with the halo fitting exactly names the halo.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace LFL1

def bothExcl (pF pL : ℝ) : Prop := pF < 0.0027 ∧ pL < 0.0027
def formB (pF pL d : ℝ) : Prop := ¬ bothExcl pF pL ∧ 9 ≤ d
def halo (pF pL d : ℝ) : Prop := ¬ bothExcl pF pL ∧ d ≤ -9
def level (pF pL d : ℝ) : Prop := ¬ bothExcl pF pL ∧ -9 < d ∧ d < 9

theorem not_both (pF pL d : ℝ) : ¬ (formB pF pL d ∧ halo pF pL d) := by
  rintro ⟨⟨_, h1⟩, ⟨_, h2⟩⟩; linarith

theorem exhaustive (pF pL d : ℝ) :
    bothExcl pF pL ∨ formB pF pL d ∨ halo pF pL d ∨ level pF pL d := by
  by_cases hb : bothExcl pF pL
  · exact Or.inl hb
  · by_cases h : 9 ≤ d
    · exact Or.inr (Or.inl ⟨hb, h⟩)
    · by_cases h2 : d ≤ -9
      · exact Or.inr (Or.inr (Or.inl ⟨hb, h2⟩))
      · exact Or.inr (Or.inr (Or.inr ⟨hb, not_le.mp h2, not_le.mp h⟩))

theorem swap (pF pL d : ℝ) : formB pF pL d ↔ halo pL pF (-d) := by
  constructor
  · rintro ⟨hb, h⟩; exact ⟨fun ⟨a, b⟩ => hb ⟨b, a⟩, by linarith⟩
  · rintro ⟨hb, h⟩; exact ⟨fun ⟨a, b⟩ => hb ⟨b, a⟩, by linarith⟩

theorem truth_F_never_halo (pF pL d : ℝ) (h : 0 ≤ d) : ¬ halo pF pL d := by
  rintro ⟨_, h2⟩; linarith

theorem truth_L_never_formB (pF pL d : ℝ) (h : d ≤ 0) : ¬ formB pF pL d := by
  rintro ⟨_, h2⟩; linarith

theorem not_separable (pF pL d : ℝ) (h : d ≤ 6.6) : ¬ formB pF pL d := by
  rintro ⟨_, h2⟩; norm_num at h; linarith

theorem dr3_ou_canonical : level 1 1 (-0.40) := by
  refine ⟨?_, by norm_num, by norm_num⟩
  rintro ⟨h, _⟩; norm_num at h

theorem dr3_ou_alt : level 1 1 (-0.02) := by
  refine ⟨?_, by norm_num, by norm_num⟩
  rintro ⟨h, _⟩; norm_num at h

theorem k3_halo (pF : ℝ) : halo pF 1 (-55.97) := by
  refine ⟨?_, by norm_num⟩
  rintro ⟨_, h⟩; norm_num at h

end LFL1
