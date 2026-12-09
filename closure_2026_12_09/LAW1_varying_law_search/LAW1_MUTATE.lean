import Mathlib

namespace LAW1

/-- LAW1 ghost lemma core: a real function on [0, inf) that is bounded above, non-decreasing and has
non-decreasing chord slopes (convex) is constant there.  NOGO2 theorem 1 makes a tide-keyed factor in the Q carrier
ghost-free only where s' >= 0 and s'' >= 0; this lemma says no bounded non-constant profile has both everywhere. -/
theorem law1_bounded_convex_mono_const (f : ℝ → ℝ) (B : ℝ)
    (hB : ∀ x, 0 ≤ x → f x ≤ B)
    (hmono : ∀ a b, 0 ≤ a → a ≤ b → f a ≤ f b)
    (hslope : ∀ a b x, 0 ≤ a → a < b → b < x → (f b - f a) / (b - a) ≤ (f x - f b) / (x - b)) :
    ∀ a b, 0 ≤ a → a < b → f a = f b := by
  intro a b ha hab
  have h1 : f a ≤ f b := hmono a b ha hab.le
  by_contra hne
  have hlt : f a < f b := lt_of_le_of_ne h1 hne
  have hba : 0 < b - a := by linarith
  have hmpos : 0 < (f b - f a) / (b - a) := div_pos (by linarith) hba
  have hfb : f b ≤ B := hB b (by linarith)
  have hq : 0 ≤ (B - f b) / ((f b - f a) / (b - a)) := div_nonneg (by linarith) hmpos.le
  have hbx : b < b + (B - f b) / ((f b - f a) / (b - a)) + 1 := by linarith
  have hs := hslope a b (b + (B - f b) / ((f b - f a) / (b - a)) + 1) ha hab hbx
  have hxb : 0 < b + (B - f b) / ((f b - f a) / (b - a)) + 1 - b := by linarith
  rw [le_div_iff₀ hxb] at hs
  have hxB := hB (b + (B - f b) / ((f b - f a) / (b - a)) + 1) (by linarith)
  have hm0 : (f b - f a) / (b - a) ≠ 0 := hmpos.ne'
  have heq : (f b - f a) / (b - a) * (b + (B - f b) / ((f b - f a) / (b - a)) + 1 - b)
      = (B - f b) + (f b - f a) / (b - a) := by
    field_simp
    ring
  linarith


-- Bookkeeping: codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def tallyOf (l : List Nat) : Nat × Nat × Nat × Nat := (count 0 l, count 1 l, count 2 l, count 3 l)
-- beats: more PASSES than the reference and no more FAILS
def beats (t r : Nat × Nat × Nat × Nat) : Bool := t.1 > r.1 && t.2.1 ≤ r.2.1
def cardsCanonical : List (List Nat) := [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 2, 2], [1, 0, 1, 0, 0, 0, 0, 3, 3, 0, 3, 1, 3, 1, 3, 2, 3], [1, 0, 0, 0, 0, 0, 0, 3, 3, 0, 3, 1, 3, 1, 3, 2, 3], [1, 0, 1, 0, 0, 0, 0, 3, 1, 0, 0, 1, 0, 1, 3, 2, 2], [1, 0, 0, 0, 0, 0, 0, 3, 1, 0, 0, 1, 0, 1, 3, 2, 2], [1, 0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 1, 3, 1, 0, 2, 3], [1, 0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 1, 3, 1, 0, 2, 3]]
def talliesCanonical : List (Nat × Nat × Nat × Nat) := [(6, 4, 1, 6), (7, 3, 1, 6), (8, 5, 2, 2), (9, 4, 2, 2), (9, 4, 1, 3), (9, 4, 1, 3)]
theorem rows17_canonical : cardsCanonical.all (fun r => r.length == 17) = true := by decide
theorem tallies_match_canonical : (cardsCanonical.drop 1).map tallyOf = talliesCanonical := by decide
theorem no_card_beats_formB_canonical : cardsCanonical.all (fun r => !beats (tallyOf r) (10, 5, 2, 0)) = true := by decide
theorem no_card_beats_seed_canonical : cardsCanonical.all (fun r => !beats (tallyOf r) (11, 4, 2, 0)) = true := by decide
theorem no_card_passes_all_canonical : cardsCanonical.all (fun r => (tallyOf r).1 != 17) = true := by decide
theorem k0_canonical : (10, 5, 2, 0) = ((10, 5, 2, 0) : Nat × Nat × Nat × Nat) ∧ (11, 4, 2, 0) = ((11, 4, 2, 0) : Nat × Nat × Nat × Nat) ∧ 0 = 0 := by decide
def cardsAlt : List (List Nat) := [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 2, 2], [1, 0, 1, 0, 0, 0, 0, 3, 3, 0, 3, 1, 3, 1, 3, 2, 3], [1, 0, 0, 0, 0, 0, 0, 3, 3, 0, 3, 1, 3, 1, 3, 2, 3], [1, 0, 1, 0, 0, 0, 0, 3, 1, 0, 3, 1, 0, 1, 3, 2, 2], [1, 0, 0, 0, 0, 0, 0, 3, 1, 0, 3, 1, 0, 1, 3, 2, 2], [1, 0, 1, 0, 0, 0, 0, 3, 3, 0, 3, 3, 3, 3, 3, 2, 3], [1, 0, 1, 0, 0, 0, 0, 3, 3, 0, 3, 3, 3, 3, 3, 2, 3]]
def talliesAlt : List (Nat × Nat × Nat × Nat) := [(6, 4, 1, 6), (7, 3, 1, 6), (7, 5, 2, 3), (8, 4, 2, 3), (6, 2, 1, 8), (6, 2, 1, 8)]
theorem rows17_alt : cardsAlt.all (fun r => r.length == 17) = true := by decide
theorem tallies_match_alt : (cardsAlt.drop 1).map tallyOf = talliesAlt := by decide
theorem no_card_beats_formB_alt : cardsAlt.all (fun r => !beats (tallyOf r) (10, 5, 2, 0)) = true := by decide
theorem no_card_beats_seed_alt : cardsAlt.all (fun r => !beats (tallyOf r) (11, 4, 2, 0)) = true := by decide
theorem no_card_passes_all_alt : cardsAlt.all (fun r => (tallyOf r).1 != 17) = true := by decide
theorem k0_alt : (10, 5, 2, 0) = ((10, 5, 2, 0) : Nat × Nat × Nat × Nat) ∧ (11, 4, 2, 0) = ((11, 4, 2, 0) : Nat × Nat × Nat × Nat) ∧ 0 = 0 := by decide

end LAW1

#print axioms LAW1.law1_bounded_convex_mono_const
