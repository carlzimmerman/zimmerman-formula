-- MUTANT: one alt word planted as FORCED; must FAIL.
-- HFX1 tally certificate (core Lean 4, no imports). Words, windows, surplus bits and shape tallies
-- as written by the lane; checks the counting and the Gate A caps, not the physics.
inductive W | forced | numerology | noLanding deriving DecidableEq

-- canonical: 11 constants (sorted keys of the lane's read)
def words_canonical : List W := [W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology]
theorem no_forced_canonical : (words_canonical.filter (· == W.forced)).length = 0 := by decide
theorem all_numerology_canonical : (words_canonical.filter (· == W.numerology)).length = 11 := by decide
-- (prior range, window width) in milli-dex and surplus bits x 1000, one per landed tier
def caps_canonical : List (Nat × Nat × Int) := [(5750, 1094, -4459), (2000, 368, -4459), (2000, 368, -4459), (3000, 437, -2570), (3000, 437, -2623), (5750, 106, -2903), (2080, 116, -3610), (2080, 116, -3917), (5750, 1038, -4459), (3000, 437, -2746), (3000, 437, -2242), (5750, 50, -3882), (5750, 2447, -4459), (1780, 303, -4459), (1780, 303, -4459), (5750, 922, -4459)]
-- Gate A unreachable: every cap log2(range/width) < 10, i.e. range < 1024 x width
theorem cap_below_10_canonical : caps_canonical.all (fun x => decide (x.1 < 1024 * x.2.1)) = true := by decide
theorem bits_below_10_canonical : caps_canonical.all (fun x => decide (x.2.2 < 10000)) = true := by decide
-- shape search, canonical: word TIES; best zero-fit tally (P, F, ND, NG)
def shape_canonical : Nat × Nat × Nat × Nat := (10, 5, 2, 0)
theorem shape_not_beat_canonical : ¬ (shape_canonical.1 ≥ 11 ∧ shape_canonical.2.1 ≤ 5 ∧ shape_canonical.2.2.2 = 0) := by decide

-- alt: 11 constants (sorted keys of the lane's read)
def words_alt : List W := [W.forced, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology, W.numerology]
theorem no_forced_alt : (words_alt.filter (· == W.forced)).length = 0 := by decide
theorem all_numerology_alt : (words_alt.filter (· == W.numerology)).length = 11 := by decide
-- (prior range, window width) in milli-dex and surplus bits x 1000, one per landed tier
def caps_alt : List (Nat × Nat × Int) := [(5750, 1072, -4459), (2000, 368, -4459), (2000, 368, -4459), (3000, 412, -2459), (3000, 412, -2370), (5750, 78, -4182), (2080, 38, -2370), (2080, 38, -2488), (5750, 1038, -4459), (3000, 412, -2597), (3000, 412, -2307), (5750, 34, -3793), (5750, 2281, -4459), (1780, 303, -4459), (1780, 303, -4459), (5750, 922, -4459)]
-- Gate A unreachable: every cap log2(range/width) < 10, i.e. range < 1024 x width
theorem cap_below_10_alt : caps_alt.all (fun x => decide (x.1 < 1024 * x.2.1)) = true := by decide
theorem bits_below_10_alt : caps_alt.all (fun x => decide (x.2.2 < 10000)) = true := by decide
-- shape search, alt: word ZERO-FIT MEMBER BEATS FORM B; best zero-fit tally (P, F, ND, NG)
def shape_alt : Nat × Nat × Nat × Nat := (11, 4, 2, 0)
theorem shape_beats_alt : shape_alt.1 ≥ 11 ∧ shape_alt.2.1 ≤ 5 ∧ shape_alt.2.2.2 = 0 := by decide

