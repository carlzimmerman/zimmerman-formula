-- EGA1 bookkeeping, written by ega1_card.py. Lean checks the bookkeeping, not the numbers.
-- Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED, 4 NOT PREDICTED; gates G0..G16; neutral drops G0, G2, G7, G15.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def neutral (l : List Nat) : List Nat := (List.range 17).filterMap (fun i => if i == 0 || i == 2 || i == 7 || i == 15 then none else l[i]?)
def word (p f p' f' : Nat) : Nat := if p == p' && f == f' then 1 else if p ≥ p' && f ≤ f' then 0 else if (p > p' && f > f') || (p < p' && f < f') then 2 else 3
-- word: 0 BEATS, 1 TIES, 2 TRADE, 3 DOES NOT BEAT
def FormB : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem t_FormB : (count 0 FormB, count 1 FormB, count 2 FormB, count 3 FormB, count 4 FormB) = (10, 5, 2, 0, 0) := by decide
theorem n_FormB : (count 0 (neutral FormB), count 1 (neutral FormB), count 2 (neutral FormB), count 3 (neutral FormB), count 4 (neutral FormB)) = (9, 3, 1, 0, 0) := by decide
def Mut1Member : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem t_Mut1Member : (count 0 Mut1Member, count 1 Mut1Member, count 2 Mut1Member, count 3 Mut1Member, count 4 Mut1Member) = (11, 4, 2, 0, 0) := by decide
theorem n_Mut1Member : (count 0 (neutral Mut1Member), count 1 (neutral Mut1Member), count 2 (neutral Mut1Member), count 3 (neutral Mut1Member), count 4 (neutral Mut1Member)) = (9, 3, 1, 0, 0) := by decide
def VRule : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 1, 1, 3, 1, 0, 2, 2]
theorem t_VRule : (count 0 VRule, count 1 VRule, count 2 VRule, count 3 VRule, count 4 VRule) = (8, 6, 2, 1, 0) := by decide
theorem n_VRule : (count 0 (neutral VRule), count 1 (neutral VRule), count 2 (neutral VRule), count 3 (neutral VRule), count 4 (neutral VRule)) = (7, 4, 1, 1, 0) := by decide
def VLaw : List Nat := [1, 0, 1, 4, 4, 4, 0, 0, 1, 4, 1, 4, 3, 1, 0, 2, 2]
theorem t_VLaw : (count 0 VLaw, count 1 VLaw, count 2 VLaw, count 3 VLaw, count 4 VLaw) = (4, 5, 2, 1, 5) := by decide
theorem n_VLaw : (count 0 (neutral VLaw), count 1 (neutral VLaw), count 2 (neutral VLaw), count 3 (neutral VLaw), count 4 (neutral VLaw)) = (3, 3, 1, 1, 5) := by decide
def VA : List Nat := [1, 3, 1, 3, 0, 0, 3, 0, 0, 0, 1, 1, 3, 1, 0, 2, 2]
theorem t_VA : (count 0 VA, count 1 VA, count 2 VA, count 3 VA, count 4 VA) = (6, 5, 2, 4, 0) := by decide
theorem n_VA : (count 0 (neutral VA), count 1 (neutral VA), count 2 (neutral VA), count 3 (neutral VA), count 4 (neutral VA)) = (5, 3, 1, 4, 0) := by decide
theorem b_letter_VRule_FormB : word (count 0 (VRule)) (count 1 (VRule)) (count 0 (FormB)) (count 1 (FormB)) = 3 := by decide
theorem b_neutral_VRule_FormB : word (count 0 (neutral VRule)) (count 1 (neutral VRule)) (count 0 (neutral FormB)) (count 1 (neutral FormB)) = 3 := by decide
theorem b_letter_VRule_Mut1Member : word (count 0 (VRule)) (count 1 (VRule)) (count 0 (Mut1Member)) (count 1 (Mut1Member)) = 3 := by decide
theorem b_neutral_VRule_Mut1Member : word (count 0 (neutral VRule)) (count 1 (neutral VRule)) (count 0 (neutral Mut1Member)) (count 1 (neutral Mut1Member)) = 3 := by decide
theorem b_letter_VLaw_FormB : word (count 0 (VLaw)) (count 1 (VLaw)) (count 0 (FormB)) (count 1 (FormB)) = 3 := by decide
theorem b_neutral_VLaw_FormB : word (count 0 (neutral VLaw)) (count 1 (neutral VLaw)) (count 0 (neutral FormB)) (count 1 (neutral FormB)) = 3 := by decide
theorem b_letter_VLaw_Mut1Member : word (count 0 (VLaw)) (count 1 (VLaw)) (count 0 (Mut1Member)) (count 1 (Mut1Member)) = 3 := by decide
theorem b_neutral_VLaw_Mut1Member : word (count 0 (neutral VLaw)) (count 1 (neutral VLaw)) (count 0 (neutral Mut1Member)) (count 1 (neutral Mut1Member)) = 3 := by decide
theorem b_letter_VA_FormB : word (count 0 (VA)) (count 1 (VA)) (count 0 (FormB)) (count 1 (FormB)) = 3 := by decide
theorem b_neutral_VA_FormB : word (count 0 (neutral VA)) (count 1 (neutral VA)) (count 0 (neutral FormB)) (count 1 (neutral FormB)) = 3 := by decide
theorem b_letter_VA_Mut1Member : word (count 0 (VA)) (count 1 (VA)) (count 0 (Mut1Member)) (count 1 (Mut1Member)) = 3 := by decide
theorem b_neutral_VA_Mut1Member : word (count 0 (neutral VA)) (count 1 (neutral VA)) (count 0 (neutral Mut1Member)) (count 1 (neutral Mut1Member)) = 3 := by decide
