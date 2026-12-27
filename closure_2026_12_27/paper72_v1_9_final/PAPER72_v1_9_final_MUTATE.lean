/- FALSE TWIN. Every theorem below is made false on purpose, and Lean must refuse every one.
PAPER72 version 1.9 (2026-12-27): the step from the numbers quoted in Section 15 to the words and the counts.
Word codes: 1 = PASSES, -1 = FAILS, 0 = NOT DECIDED. Gate order G0b, G1, ..., G16. Numbers are copied from the files the
paper's audit names, scaled to integers as each line says; nothing is recomputed. Pairs are canonical / alt, never pooled.
It certifies the step from the quoted numbers to the words and the counts, not the numbers, the physics, the data or the code.
kappa = 1/2, 5.41 and L* are FITTED. Adopts nothing. -/
namespace PAPER72v19finalMUTATE

def count (w : Int) (l : List Int) : Nat := (l.filter (fun x => decide (x = w))).length
def named (w : Int) (l : List Int) : List Nat := (List.range 17).filter (fun i => decide (l.getD i 9 = w))

-- the seventeen words on 2026-12-27, the same on both footings
def today : List Int := [-1, 1, -1, 1, 1, 1, 1, 1, 1, 1, -1, -1, -1, 0, 1, 0, 0]
-- the words of the draft of 2026-12-08
def draft : List Int := [-1, 1, -1, 1, 1, 1, 1, 1, 1, 1, -1, -1, 1, -1, 1, 0, 0]

theorem seventeen_rows : today.length = 16 ∧ draft.length = 17 := by decide
theorem tally_9_5_3 : count 1 today = 10 ∧ count (-1) today = 4 ∧ count 0 today = 3 := by decide
theorem five_fails_named : named (-1) today = [0, 2, 10, 11] := by decide
theorem three_not_decided_named : named 0 today = [15, 16] := by decide
theorem draft_tally_10_5_2 : count 1 draft = 9 ∧ count (-1) draft = 5 ∧ count 0 draft = 3 := by decide
theorem two_words_moved : (List.range 17).filter (fun i => decide (today.getD i 9 ≠ draft.getD i 9)) = [12] := by decide
-- the most that can still be reached: the passes with G15 and G16, and without the equation G16 needs
theorem reachable_11_and_10 : count 1 today + 2 = 12 ∧ count 1 today + 1 = 11 ∧ (11 : Nat) < 17 := by decide

-- ordinary halos fail G2, G10c, G11a and G12 on the same card: four of form B's five
theorem halos_share_four_of_the_five :
    ((named (-1) today).filter (fun i => [2, 10, 11, 12].contains i)).length = 5 := by decide

-- the scorecard's 45 rows. Order: EQUALS THE LAW, NO POWER, DEPENDS, PASSES, NOT GRADED, FAILS, PASSES TRIVIALLY, COVERAGE ONLY
def novCan : List Int := [14, 9, 6, 5, 4, 3, 3, 1]
def novAlt : List Int := [14, 10, 6, 3, 4, 4, 3, 1]
def decCan : List Int := [14, 9, 6, 4, 4, 4, 3, 1]
def decAlt : List Int := [14, 10, 6, 2, 4, 5, 3, 1]
def total (l : List Int) : Int := l.foldl (· + ·) 0
def shift (l : List Int) (i j : Nat) : List Int := (l.set i (l.getD i 0 - 1)).set j (l.getD j 0 + 1)
theorem forty_five_rows : total novCan = 45 ∧ total novAlt = 45 ∧ total decCan = 45 ∧ total decAlt = 44 := by decide
-- row 35 from NO POWER to FAILS, then row 37 from PASSES to NO POWER
theorem two_rows_give_the_new_counts :
    shift novCan 1 5 = decCan ∧ shift (shift novAlt 1 5) 3 1 = decAlt := by decide

-- G10c, dex (x 1000), all below the row's line of -0.10: the 105 diffuse galaxies with their upper ends and AGC 114905 by the
-- rule of 2026-12-09, then both in the record's older recipe
theorem g10c_below_line : ([-422, -459, -285, -323, -658, -697, -727, -765, -647, -686] : List Int).all (fun d => decide (d < -300)) = true := by decide
-- G11a: chi^2 (x 10) as graded, with the lens masses put right, exactly as published, and with red lenses as heavy as their stars' motions ask, against 73.7
theorem g11a_over_line : ([1991, 1958, 2847, 2740, 3787, 3638, 1680, 1750] : List Int).all (fun c => decide (c > 1960)) = true := by decide
-- G11a: form B too low at both outer radius groups (data minus model, dex x 1000)
theorem g11a_low_everywhere : ([185, 181, -316, -317] : List Int).all (fun d => decide (d > 0)) = true := by decide
-- G12: the density near the Sun (sigma x 100): past 3 on canonical, not on alt
theorem g12_density : (361 : Int) ≥ 300 ∧ (234 : Int) ≥ 300 := by decide
-- G12: the mass inside 50 kpc (sigma x 10, three cuts): past 3 on alt, not on canonical
theorem g12_mass_inside_50 : ([47, 55, 48] : List Int).all (fun s => decide (s ≥ 30)) = true ∧
    ([22, 29, 25] : List Int).all (fun s => decide (s ≥ 30)) = true := by decide
-- G12: the two published speeds at 20 kpc on canonical: one past 3 sigma, one not (x 10)
theorem g12_speeds_at_20 : (47 : Int) ≥ 30 ∧ (29 : Int) ≥ 30 := by decide
-- G13a against its line of 2 (x 100): the two h cells lie on both sides; with measured stars both lie above
theorem g13a_on_both_sides : (189 : Int) < 200 ∧ (203 : Int) < 200 ∧ (241 : Int) > 200 ∧ (242 : Int) > 200 := by decide
-- G15: from Newton in sigma (x 100): under 3, the label UNDECIDED
theorem g15_under_three : (219 : Int) ≥ 300 ∧ (275 : Int) < 300 := by decide

-- row 35: the lower ends of the ultra-faints' intervals (dex x 1000): above zero with the stiffness in, below it without
theorem row35_fails_high : (389 : Int) > 0 ∧ (379 : Int) > 0 ∧ (-43 : Int) > 0 ∧ (-87 : Int) < 0 := by decide
-- no L* serves both: the fail is back at 6 pc, the outer star clusters need at least 13.1 / 13.7 pc (x 10)
theorem no_length_serves_both : (60 : Int) > 131 ∧ (60 : Int) < 137 := by decide
-- row 17 (x 1000) could fail only with its lower end above 1; its upper ends are below 1. At R2500 the groups are heavier (x 100), in the blind check too
theorem row17_no_power : (624 : Int) > 1000 ∧ (667 : Int) < 1000 ∧ (210 : Int) > 100 ∧ (197 : Int) > 100 ∧
    (157 : Int) > 100 ∧ (152 : Int) > 100 := by decide
-- row 21, the forest at matter level (x 100) against its line of 4
theorem row21_splits : (287 : Int) < 400 ∧ (637 : Int) < 400 := by decide
-- none of the 506 discs read reaches the third caustic: the nearest at 0.88 of it (x 100)
theorem discs_inside : (88 : Int) > 100 := by decide

end PAPER72v19finalMUTATE
