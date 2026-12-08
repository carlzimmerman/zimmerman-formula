/- PAPER72 version 1.9: the step from the numbers quoted in Section 15 to the words and the counts.
Word codes: 1 = PASSES, -1 = FAILS, 0 = NOT DECIDED. Gate order G0, G1, ..., G16. Numbers are copied from the files
the paper's audit names (scaled to integers as stated on each line); nothing is recomputed. It certifies the step from
the quoted numbers to the words and the counts, not the numbers, the physics, the data or the code.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. -/
namespace PAPER72v19M

def count (w : Int) (l : List Int) : Nat := (l.filter (fun x => decide (x = w))).length

-- the sixteen frozen gates (ARA3), with G8 by the owner's package of 2026-12-04
def sixteen : List Int := [-1, 1, -1, 1, 1, 1, 1, 1, 1, 1, -1, -1, 1, -1, 1, 0]
-- G16 by decision 2026-12-07n
def g16 : Int := 0
def seventeen : List Int := sixteen ++ [g16]
theorem tally_10_5_2 : count 1 seventeen = 10 ∧ count (-1) seventeen = 5 ∧ count 0 seventeen = 2 := by decide
theorem seventeen_rows : seventeen.length = 17 := by decide
-- the five FAILS are G0, G2, G10, G11, G13
def failIdx : List Nat := (List.range 17).filter (fun i => decide (seventeen.getD i 9 = -1))
theorem five_fails_named : failIdx = [0, 2, 10, 11, 13] := by decide
theorem two_not_decided_named : (List.range 17).filter (fun i => decide (seventeen.getD i 9 = 0)) = [15, 16] := by decide

-- G10 by decision 2026-12-08a (x 1000; line 0.15): the parent FAILS through G10c
def line : Int := 150
def g10bCanGraded : Int := 170
def g10dKroupa : List Int := [210, 189]
def g10cDelta : List Int := [-727, -765, -647, -686]   -- AGC 114905 outer Delta can / alt; HUD class median can / alt
theorem g10b_graded_over_line : g10bCanGraded > line := by decide
theorem g10d_graded_over_line : g10dKroupa.all (fun d => decide (d > line)) = true := by decide
theorem g10c_below_zero : g10cDelta.all (fun d => decide (d < 0)) = true := by decide
def subrows : List Int := [1, 0, 1, -1, 0, 0]   -- G10a, G10b can, G10b alt, G10c, G10d can, G10d alt
def parent (s : List Int) : Int := if s.any (fun x => decide (x = -1)) then -1 else if s.all (fun x => decide (x = 1)) then 1 else 0
theorem g10_fails_through_g10c : parent subrows = -1 ∧ parent (subrows.set 3 0) = 0 := by decide

-- G11a with rule 6's layout at P9 (FBR1, central corner, each region counted once; x 1000): 0.5-1.1 Mpc short by
-- +0.142 / +0.139 dex (model below the data), 1.3-2.7 Mpc over by -0.316 / -0.317 dex; either group fails
theorem g11a_short : (142 : Int) > 0 ∧ (139 : Int) > 0 ∧ (-316 : Int) < 0 ∧ (-317 : Int) < 0 := by decide
-- G13a: ZN4 +4.41 with statistics only against the line Z <= 2 (x 100)
def zLine : Int := 200
theorem g13a_over_line : (441 : Int) > zLine := by decide
-- G15: +2.19 / +2.75 sigma from Newton: under 3, the label UNDECIDED (x 100)
theorem g15_under_three_sigma : (219 : Int) < 300 ∧ (275 : Int) < 300 := by decide

-- PAL1: Pal 4 under form B, Delta chi2 (form B - Newton) +1.78 / +1.82 against the 3.84 line (x 100)
theorem pal1_pal4_consistent : (178 : Int) < 384 ∧ (182 : Int) < 384 := by decide
-- P4R1: the unscreened law at Pal 4; central cell Delta +15.09 / +17.08 (NEWTON PREFERRED), justified corner
-- -0.92 / -0.62 (FORM B CONSISTENT): one justified cell does not reject, so the rejection is NOT ROBUST (x 100)
def p4r1Central : List Int := [1509, 1708]
def p4r1Corner : List Int := [-92, -62]
theorem p4r1_not_robust : p4r1Central.all (fun d => decide (d > 0)) = true ∧ p4r1Corner.all (fun d => decide (d < 0)) = true := by decide
-- RKZ5: the round readings need R_d 1.91-2.16 kpc against the star counts' 2.64 +- 0.13 (x 100), outside 2 sigma
theorem rkz5_round_needs_short_disc : (216 : Int) < 264 - 2 * 13 ∧ (191 : Int) < 264 - 2 * 13 := by decide

-- PLANTED FALSE: six FAILS (G10 counted twice, or G16 read as FAILS as in the superseded 12-07l). Must not compile.
theorem planted_six_fails : count (-1) (sixteen ++ [-1]) = 5 := by decide
end PAPER72v19M
