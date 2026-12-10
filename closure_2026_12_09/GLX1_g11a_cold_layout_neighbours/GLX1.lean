-- GLX1 bookkeeping, written by glx1_card.py. Lean checks the word arithmetic and the card tallies, not the numbers.
-- word: 0 FORCED PASS, 1 CHOSEN PASS, 2 MOVES, 3 NO, 4 NO VERDICT; card codes 0 P, 1 F, 2 ND, 3 NG, 4 NP
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
-- f: forced passes [C0, C5r, C5u, C5s]; k: chosen passes; drop: chi2 drop in per mille; mv: best G1M/G3M move toward data in milli-dex; ok: controls
def word (ok : Bool) (f : List Nat) (k drop mv : Nat) : Nat :=
  if !ok then 4 else if f[0]? == some 1 || (f[1]? == some 1 && f[2]? == some 1 && f[3]? == some 1) then 0
  else if count 1 f + k > 0 then 1 else if drop ≥ 200 || mv ≥ 50 then 2 else 3
theorem w_canonical : word true [0, 0, 0, 0] 0 237 62 = 2 := by decide
def card_canonical : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem t_canonical : (count 0 card_canonical, count 1 card_canonical, count 2 card_canonical, count 3 card_canonical, count 4 card_canonical) = (10, 5, 2, 0, 0) := by decide
theorem w_alt : word true [0, 0, 0, 0] 0 223 62 = 2 := by decide
def card_alt : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem t_alt : (count 0 card_alt, count 1 card_alt, count 2 card_alt, count 3 card_alt, count 4 card_alt) = (10, 5, 2, 0, 0) := by decide
