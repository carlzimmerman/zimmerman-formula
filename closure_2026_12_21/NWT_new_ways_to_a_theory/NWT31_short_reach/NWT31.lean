import Mathlib

/-!
# NWT31: a law that ends, or yields, inside the counted cold lump

Lean certifies that the conclusions follow from the premises, not the premises (the data, the count of lumps, the scan).
-/

namespace NWT31
open Real

/-- The law's extra pull for a Newtonian pull `g` of the baryons. -/
noncomputable def extra (a g : ℝ) : ℝ := sqrt (g ^ 2 / 4 + a * g) - g / 2

/-- The extra pull is never negative. -/
theorem extra_nonneg (a g : ℝ) (ha : 0 ≤ a) (hg : 0 ≤ g) : 0 ≤ extra a g := by
  have h : g / 2 ≤ sqrt (g ^ 2 / 4 + a * g) := by
    apply le_sqrt_of_sq_le; nlinarith [mul_nonneg ha hg]
  unfold extra; linarith

/-- **Yielding never counts twice.** The larger of the law's extra pull `e` and the cold pull `c` is what is left of their sum after taking away the smaller. -/
theorem yield_eq_sum_minus_overlap (b e c : ℝ) : max (b + e) (b + c) = b + e + c - min e c := by
  rw [max_add_add_left]; have := max_add_min e c; linarith

/-- So the yielding arm pulls no more than law plus lump, and no less than either alone. -/
theorem yield_between (b e c : ℝ) (he : 0 ≤ e) (hc : 0 ≤ c) :
    b + e ≤ max (b + e) (b + c) ∧ b + c ≤ max (b + e) (b + c) ∧ max (b + e) (b + c) ≤ b + e + c := by
  refine ⟨le_max_left _ _, le_max_right _ _, max_le ?_ ?_⟩ <;> linarith

/-- **No common share.** If one row needs at most `s1` of the lump and another at least `s2 > s1`, no single share passes both. -/
theorem no_common_share (P Q : ℝ → Prop) (s1 s2 : ℝ) (h : s1 < s2) (hP : ∀ s, P s → s ≤ s1) (hQ : ∀ s, Q s → s2 ≤ s) :
    ¬ ∃ s, P s ∧ Q s := by
  rintro ⟨s, p, q⟩; linarith [hP s p, hQ s q]

/-- A row the law's best setting fails cannot be counted for the law: rows passed by both sides decide nothing. -/
theorem needed_and_not_needed_exclude {S R : Type*} (pass : S → R → Prop) (P : R → Prop)
    (needed : ¬ ∃ n, ∀ r, P r → pass n r) (notNeeded : ∃ n, ∀ r, P r → pass n r) : False := needed notNeeded

/-- **More rows asked for, fewer rivals left.** If no setting without the law passes a subset of the rows, none passes them all. -/
theorem needed_mono {S R : Type*} (pass : S → R → Prop) (P Q : R → Prop) (hPQ : ∀ r, P r → Q r)
    (h : ¬ ∃ n, ∀ r, P r → pass n r) : ¬ ∃ n, ∀ r, Q r → pass n r :=
  fun ⟨n, hn⟩ => h ⟨n, fun r hr => hn r (hPQ r hr)⟩

end NWT31

#print axioms NWT31.extra_nonneg
#print axioms NWT31.yield_eq_sum_minus_overlap
#print axioms NWT31.yield_between
#print axioms NWT31.no_common_share
#print axioms NWT31.needed_and_not_needed_exclude
#print axioms NWT31.needed_mono
