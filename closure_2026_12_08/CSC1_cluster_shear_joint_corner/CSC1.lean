-- CSC1: each footing's word re-derived by decide from Z x 1000 (rounded) per cell; REACHES iff at some graded f*
-- both h cells have Z <= 2 (2000).
inductive W | reaches | stands deriving DecidableEq, Repr
def word (a b c d : Int) : W := if (a <= 2000 && b <= 2000) || (c <= 2000 && d <= 2000) then W.reaches else W.stands
theorem canonical_gen : word (2064) (1968) (1751) (1673) = W.reaches := by decide
theorem canonical_strict : word (3976) (3623) (3708) (3370) = W.stands := by decide
theorem canonical_mut : word (8350) (7713) (8156) (7529) = W.stands := by decide
theorem canonical_r : word (5408) (5031) (5160) (4796) = W.stands := by decide
theorem alt_gen : word (2051) (1954) (1739) (1660) = W.reaches := by decide
theorem alt_strict : word (3963) (3608) (3696) (3355) = W.stands := by decide
theorem alt_mut : word (8359) (7716) (8165) (7532) = W.stands := by decide
theorem alt_r : word (5407) (5026) (5159) (4791) = W.stands := by decide
