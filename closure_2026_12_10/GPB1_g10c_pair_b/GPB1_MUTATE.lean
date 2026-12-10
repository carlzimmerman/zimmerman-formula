-- GPB1: G10c-DATA word per footing. best = corrected HUD offset at the most favourable allowed corner x1000;
-- lift = best - observed x1000. CLOSES if best >= -100; PARTIAL if lift >= 50; else DOES NOT MOVE.
inductive W | closes | partly | doesNotMove deriving DecidableEq, Repr
def word (best lift : Int) : W := if best >= -100 then W.closes else if lift >= 50 then W.partly else W.doesNotMove
theorem canonical_word_flipped : word (-206) (300) = W.closes := by decide
