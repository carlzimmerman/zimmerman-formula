-- DR4BR1 MUTATE twin: every theorem has one false change and the same proof; each must fail.
/-
DR4BR1: Lean statements for the branch registry's logic (FROZEN_CRITERIA.md sections 1-2, AMENDMENT_A1.md (c),
AMENDMENT_A2.md, and the correction A3). They certify the logic, not the physics and no number of the lane.

Profile rule, chi^2 values cN (Newton), cS (the chain at its best xi), cSf (the chain at its floor, so cS <= cSf),
cL (the bare law):
  condN := cL - cN >= 9 and cSf - cN >= 9          (A1 (c))
  condS := cS <= cN - 9 and cS <= cL - 9
  condL := cL <= cN - 9 and cL <= cS - 9

  a1_overlap          : A1 (c) as written lets condN and condS hold together (a small boost the chain fits at a xi above
                        its floor), so the order of evaluation decides; A3 evaluates condS first.
  s_l_exclusive       : condS and condL never hold together.
  n_l_exclusive       : condN and condL never hold together.
  a3_unique           : with A3's order (BS if condS; else BN if condN; else BL if condL) at most one branch is named,
                        and BN is named only when condS fails.
  newton_needs_both   : a BN name implies the bare law and the chain at its floor both fit worse than Newton by >= 9.
  branch_bands        : the gamma-hat bands of section 1 (ceiling c < falsification line f < guard g) are disjoint and
                        cover [1, infinity): every gamma-hat >= 1 falls in exactly one of [1, c], (c, f), [f, g], (g, inf).
  guard_naming        : in the guard zone a branch can be named only as BL, and only when condL holds (A2).

kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
-/
import Mathlib

namespace DR4BR1M

def condN (cN cSf cL : ℝ) : Prop := 9 ≤ cL - cN ∧ 9 ≤ cSf - cN
def condS (cN cS cL : ℝ) : Prop := cS ≤ cN - 9 ∧ cS ≤ cL - 9
def condL (cN cS cL : ℝ) : Prop := cL ≤ cN - 9 ∧ cL ≤ cS - 9

theorem a1_overlap : ∃ cN cS cSf cL : ℝ, cS ≤ cSf ∧ condN cN cSf cL ∧ condL cN cS cL := by
  refine ⟨20, 5, 40, 40, by norm_num, ?_, ?_⟩ <;> constructor <;> norm_num

theorem s_l_exclusive (cN cS cL : ℝ) : ¬ (condS cN cS cL ∧ cS ≤ cL) := by
  rintro ⟨⟨_, h2⟩, ⟨_, h4⟩⟩
  linarith

theorem n_l_exclusive (cN cS cSf cL : ℝ) : ¬ (condN cN cSf cL ∧ cL ≤ cN + 10) := by
  rintro ⟨⟨h1, _⟩, ⟨h3, _⟩⟩
  linarith

inductive Branch | BN | BS | BL | none
  deriving DecidableEq

open Classical in
noncomputable def rule (cN cS cSf cL : ℝ) : Branch :=
  if condS cN cS cL then Branch.BS
  else if condN cN cSf cL then Branch.BN
  else if condL cN cS cL then Branch.BL
  else Branch.none

theorem a3_unique (cN cS cSf cL : ℝ) :
    (rule cN cS cSf cL = Branch.BN → ¬ condS cN cS cL ∧ condN cN cSf cL) ∧
    (rule cN cS cSf cL = Branch.BS → condL cN cS cL) ∧
    (rule cN cS cSf cL = Branch.BL → condL cN cS cL ∧ ¬ condS cN cS cL ∧ ¬ condN cN cSf cL) := by
  unfold rule
  refine ⟨?_, ?_, ?_⟩ <;> intro h <;> split_ifs at h with h1 h2 h3 <;> simp_all

theorem newton_needs_both (cN cS cSf cL : ℝ) (h : rule cN cS cSf cL = Branch.BN) :
    10 ≤ cL - cN ∧ 9 ≤ cSf - cN :=
  ((a3_unique cN cS cSf cL).1 h).2

theorem branch_bands (c f g x : ℝ) (hc : 1 ≤ c) (hcf : c < f) (hfg : f ≤ g) (hx : 1 ≤ x) :
    (x ≤ c ∨ (c < x ∧ x < f) ∨ (f ≤ x ∧ x ≤ g) ∨ g < x) ∧
    ¬ (x ≤ c ∧ c ≤ x) ∧ ¬ (x < f ∧ f ≤ x) ∧ ¬ (x ≤ g ∧ g < x) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · by_cases h1 : x ≤ c
    · exact Or.inl h1
    · by_cases h2 : x < f
      · exact Or.inr (Or.inl ⟨not_le.mp h1, h2⟩)
      · by_cases h3 : x ≤ g
        · exact Or.inr (Or.inr (Or.inl ⟨not_lt.mp h2, h3⟩))
        · exact Or.inr (Or.inr (Or.inr (not_le.mp h3)))
  · rintro ⟨a, b⟩; linarith
  · rintro ⟨a, b⟩; linarith
  · rintro ⟨a, b⟩; linarith

open Classical in
/-- A2: in the guard zone only BL can be named, and only if condL holds (rejection and contamination are separate gates). -/
noncomputable def guardName (cN cS cL : ℝ) (gates : Prop) : Branch :=
  if condL cN cS cL ∧ gates then Branch.BL else Branch.none

theorem guard_naming (cN cS cL : ℝ) (gates : Prop) :
    (guardName cN cS cL gates = Branch.BL ∨ guardName cN cS cL gates = Branch.none) ∧
    (guardName cN cS cL gates = Branch.BL → condS cN cS cL) := by
  unfold guardName
  constructor
  · split_ifs
    · exact Or.inl rfl
    · exact Or.inr rfl
  · intro h
    split_ifs at h with hh
    exact hh.1

end DR4BR1M
