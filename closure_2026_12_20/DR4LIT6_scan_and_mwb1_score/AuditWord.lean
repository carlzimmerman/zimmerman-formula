import Mathlib
/-! DR4LIT6 addendum A1: the audit word rule, with the graded distances as hypotheses. -/
namespace DR4LIT6

/-- HOLDS: rho distance at least 3 on both footings. -/
def holds (dc da : ℝ) : Prop := 3 ≤ dc ∧ 3 ≤ da

/-- DISSOLVES: some footing has rho distance at most 2 and disc distance at most 2. -/
def dissolves (dc sc da sa : ℝ) : Prop := (dc ≤ 2 ∧ sc ≤ 2) ∨ (da ≤ 2 ∧ sa ≤ 2)

theorem holds_excludes_dissolve (dc sc da sa : ℝ) (h : holds dc da) : ¬ dissolves dc sc da sa := by
  rintro (⟨h1, _⟩ | ⟨h1, _⟩) <;> [linarith [h.1]; linarith [h.2]]

/-- the graded primary distances (census s = 1, stellar weights): 12.96 canonical, 11.55 alt -/
theorem graded_holds (dc da : ℝ) (hc : dc = 12.96) (ha : da = 11.55) : holds dc da := by
  constructor <;> linarith

/-- Sigma(1.1): form B's flattened field gives 91.30 (canonical) against 66.0 +- 4.5: distance above 5. -/
theorem kz_tension (m s v : ℝ) (hm : m = 66.0) (hs : s = 4.5) (hv : v = 91.30) : 5 < (v - m) / s := by
  subst hm hs hv; norm_num

/-- M2 does not bite: fitted round-halo density off by 74.7 % > 15 %. -/
theorem m2_no_bite (e : ℝ) (he : e = 0.747) : ¬ e < 0.15 := by
  subst he; norm_num

end DR4LIT6

#print axioms DR4LIT6.holds_excludes_dissolve
#print axioms DR4LIT6.graded_holds
#print axioms DR4LIT6.kz_tension
#print axioms DR4LIT6.m2_no_bite
