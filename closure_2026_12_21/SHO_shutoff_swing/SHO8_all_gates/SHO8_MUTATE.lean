/-
SHO8 MUTATED twin (each theorem named *_bad is false and must FAIL; the others are the true lemmas it uses): can all 17 gates hold together, for ANY theory and ANY data?
It certifies what follows from the gate clauses as they are written on record. It says nothing about nature and moves
no gate word. Clauses (sources in RESULT.md):
  G2  PASS : A <= g <= U  and  g - 1 > 3 s        (the wide-binary value sits in the band, Newton disfavoured)
  G15 PASS : A - g >= 3 s  and  |g - 1| < 2 t     (the band's lower edge is excluded, Newton allowed)
  both read the same sample (same g), s >= 0.020 by the frozen error floor
  G11a PASS: 0.90 F <= P                          (F, P = the two population fractions on record)
G0b, G10c and G16 are left completely free here: the bound does not assume that any of them fails.
Build: (cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/SHO_shutoff_swing/SHO8_all_gates/SHO8.lean)
-/
import Mathlib

namespace SHO8M

/-- G2's pass clause: measured value `g`, band `[A, U]`, error `s`. -/
def G2Pass (g A U s : ℝ) : Prop := A ≤ g ∧ g ≤ U ∧ g - 1 > 3 * s

/-- G15's pass clause: same `g`, `A`, `s`; `t` is the second error the clause uses. -/
def G15Pass (g A s t : ℝ) : Prop := A - g ≥ 3 * s ∧ |g - 1| < 2 * t

/-- No measured value passes both G2 and G15. The theory does not enter. -/
theorem g2_g15_exclusive (g A U s t : ℝ) (hs : (0.020 : ℝ) ≤ s) :
    ¬ (G2Pass g A U s ∧ G15Pass g A s t) := by
  rintro ⟨⟨h1, _, _⟩, ⟨h2, _⟩⟩
  linarith


theorem g2_g15_exclusive_bad (g A U s t : ℝ) (hs : s ≤ (0.020 : ℝ)) :
    ¬ (G2Pass g A U s ∧ G15Pass g A s t) := by
  rintro ⟨⟨h1, _, _⟩, ⟨h2, _⟩⟩
  linarith

/-- The population fractions on record. -/
def F : ℝ := 0.5617840865190561
def P : ℝ := 0.4382159134809439

/-- The two fractions add to one. -/
theorem fractions_sum : F + P = 1 := by unfold F P; norm_num


theorem fractions_sum_bad : F + P = 0.99 := by unfold F P; norm_num

/-- G11a's supply clause is false for the fractions on record. -/
theorem g11a_clause_false : ¬ (0.90 * F ≤ P) := by unfold F P; norm_num


theorem g11a_clause_false_bad : ¬ (0.75 * F ≤ P) := by unfold F P; norm_num

/-- For fractions adding to one, the clause needs `F <= 10/19`. -/
theorem g11a_needs (f p : ℝ) (h : f + p = 1) : 0.90 * f ≤ p ↔ f ≤ 10 / 19 := by
  constructor <;> intro h1 <;> [linarith; linarith]


theorem g11a_needs_bad (f p : ℝ) (h : f + p = 1) : 0.90 * f ≤ p ↔ f ≤ 9 / 19 := by
  constructor <;> intro h1 <;> [linarith; linarith]

/-- The recorded `F` is above `10/19`. -/
theorem g11a_F_too_big : (10 : ℝ) / 19 < F := by unfold F; norm_num


theorem g11a_F_too_big_bad : (11 : ℝ) / 19 < F := by unfold F; norm_num

/-- The 17 gates. -/
inductive Gate
  | G0b | G1 | G2 | G3 | G4 | G5 | G6 | G7 | G8 | G9 | G10c | G11a | G12 | G13a | G14 | G15 | G16
  deriving DecidableEq

/-- The list of all gates, written out. -/
instance : Fintype Gate where
  elems := {.G0b, .G1, .G2, .G3, .G4, .G5, .G6, .G7, .G8, .G9, .G10c, .G11a, .G12, .G13a, .G14, .G15, .G16}
  complete := by intro x; cases x <;> decide

theorem gate_count : Fintype.card Gate = 17 := by decide


theorem gate_count_bad : Fintype.card Gate = 16 := by decide

/-- A scorecard respects the clauses if a PASS on G2, G15 or G11a implies that gate's clause, with one sample shared by
G2 and G15. The theory being graded is arbitrary: it only shows up through `w`. -/
structure Respects (w : Gate → Bool) (g A U s t : ℝ) : Prop where
  floor : (0.020 : ℝ) ≤ s
  g2 : w Gate.G2 = true → G2Pass g A U s
  g15 : w Gate.G15 = true → G15Pass g A s t
  g11a : w Gate.G11a = true → 0.90 * F ≤ P

/-- No theory and no data give 17 of 17 under the clauses as written. -/
theorem no_seventeen (w : Gate → Bool) (g A U s t : ℝ) (h : Respects w g A U s t) :
    ¬ ∀ x, w x = true := by
  intro hall
  exact g2_g15_exclusive g A U s t h.floor ⟨h.g2 (hall _), h.g15 (hall _)⟩


theorem no_seventeen_bad (w : Gate → Bool) (g A U s t : ℝ) (h : Respects w g A U s t) :
    ¬ ∀ x, x ≠ Gate.G2 ∧ x ≠ Gate.G11a → w x = true := by
  intro hall
  exact g2_g15_exclusive g A U s t h.floor ⟨h.g2 (hall _), h.g15 (hall _)⟩

/-- The number of passes. -/
def passes (w : Gate → Bool) : ℕ := (Finset.univ.filter fun x => w x = true).card

/-- The best possible score is 15, even granting G0b, G10c and G16. -/
theorem at_most_fifteen (w : Gate → Bool) (g A U s t : ℝ) (h : Respects w g A U s t) : passes w ≤ 15 := by
  have h11 : w Gate.G11a ≠ true := fun hw => g11a_clause_false (h.g11a hw)
  have hex : w Gate.G2 ≠ true ∨ w Gate.G15 ≠ true := by
    by_contra hc
    have hc2 : w Gate.G2 = true := by
      by_contra h2; exact hc (Or.inl h2)
    have hc15 : w Gate.G15 = true := by
      by_contra h15; exact hc (Or.inr h15)
    exact g2_g15_exclusive g A U s t h.floor ⟨h.g2 hc2, h.g15 hc15⟩
  unfold passes
  rcases hex with h2 | h15
  · have hsub : (Finset.univ.filter fun x => w x = true) ⊆ (Finset.univ.erase Gate.G11a).erase Gate.G2 := by
      intro x hx
      have hx' := (Finset.mem_filter.mp hx).2
      refine Finset.mem_erase.mpr ⟨?_, Finset.mem_erase.mpr ⟨?_, Finset.mem_univ _⟩⟩
      · rintro rfl; exact h2 hx'
      · rintro rfl; exact h11 hx'
    calc _ ≤ _ := Finset.card_le_card hsub
      _ = 15 := by decide
  · have hsub : (Finset.univ.filter fun x => w x = true) ⊆ (Finset.univ.erase Gate.G11a).erase Gate.G15 := by
      intro x hx
      have hx' := (Finset.mem_filter.mp hx).2
      refine Finset.mem_erase.mpr ⟨?_, Finset.mem_erase.mpr ⟨?_, Finset.mem_univ _⟩⟩
      · rintro rfl; exact h15 hx'
      · rintro rfl; exact h11 hx'
    calc _ ≤ _ := Finset.card_le_card hsub
      _ = 15 := by decide


theorem at_most_fifteen_bad (w : Gate → Bool) (g A U s t : ℝ) (h : Respects w g A U s t) : passes w ≤ 14 := by
  have h11 : w Gate.G11a ≠ true := fun hw => g11a_clause_false (h.g11a hw)
  have hex : w Gate.G2 ≠ true ∨ w Gate.G15 ≠ true := by
    by_contra hc
    have hc2 : w Gate.G2 = true := by
      by_contra h2; exact hc (Or.inl h2)
    have hc15 : w Gate.G15 = true := by
      by_contra h15; exact hc (Or.inr h15)
    exact g2_g15_exclusive g A U s t h.floor ⟨h.g2 hc2, h.g15 hc15⟩
  unfold passes
  rcases hex with h2 | h15
  · have hsub : (Finset.univ.filter fun x => w x = true) ⊆ (Finset.univ.erase Gate.G11a).erase Gate.G2 := by
      intro x hx
      have hx' := (Finset.mem_filter.mp hx).2
      refine Finset.mem_erase.mpr ⟨?_, Finset.mem_erase.mpr ⟨?_, Finset.mem_univ _⟩⟩
      · rintro rfl; exact h2 hx'
      · rintro rfl; exact h11 hx'
    calc _ ≤ _ := Finset.card_le_card hsub
      _ = 14 := by decide
  · have hsub : (Finset.univ.filter fun x => w x = true) ⊆ (Finset.univ.erase Gate.G11a).erase Gate.G15 := by
      intro x hx
      have hx' := (Finset.mem_filter.mp hx).2
      refine Finset.mem_erase.mpr ⟨?_, Finset.mem_erase.mpr ⟨?_, Finset.mem_univ _⟩⟩
      · rintro rfl; exact h15 hx'
      · rintro rfl; exact h11 hx'
    calc _ ≤ _ := Finset.card_le_card hsub
      _ = 14 := by decide

/-- The bound is sharp: an explicit scorecard with 15 passes respects the clauses (canonical band, g = 1, s = 0.02). -/
theorem fifteen_attained : ∃ w : Gate → Bool, Respects w 1 1.1614 1.1814 0.02 0.02 ∧ passes w = 15 := by
  refine ⟨fun x => decide (x ≠ Gate.G2 ∧ x ≠ Gate.G11a), ⟨by norm_num, ?_, ?_, ?_⟩, by decide⟩
  · intro h; exact absurd h (by decide)
  · intro _; exact ⟨by norm_num, by norm_num⟩
  · intro h; exact absurd h (by decide)


theorem fifteen_attained_bad : ∃ w : Gate → Bool, Respects w 1 1.1614 1.1814 0.02 0.02 ∧ passes w = 16 := by
  refine ⟨fun x => decide (x ≠ Gate.G2 ∧ x ≠ Gate.G11a), ⟨by norm_num, ?_, ?_, ?_⟩, by decide⟩
  · intro h; exact absurd h (by decide)
  · intro _; exact ⟨by norm_num, by norm_num⟩
  · intro h; exact absurd h (by decide)

end SHO8M

