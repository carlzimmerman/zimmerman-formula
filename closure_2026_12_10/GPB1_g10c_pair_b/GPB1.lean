-- GPB1: G10c-DATA word per footing. best = corrected HUD offset at the most favourable allowed corner x1000;
-- lift = best - observed x1000. CLOSES if best >= -100; PARTIAL if lift >= 50; else DOES NOT MOVE.
inductive W | closes | partly | doesNotMove deriving DecidableEq, Repr
def word (best lift : Int) : W := if best >= -100 then W.closes else if lift >= 50 then W.partly else W.doesNotMove
theorem canonical_word : word (-206) (300) = W.partly := by decide
theorem canonical_central_not_closed : word (-419) (88) ≠ W.closes := by decide
theorem alt_word : word (-243) (302) = W.partly := by decide
theorem alt_central_not_closed : word (-457) (88) ≠ W.closes := by decide
