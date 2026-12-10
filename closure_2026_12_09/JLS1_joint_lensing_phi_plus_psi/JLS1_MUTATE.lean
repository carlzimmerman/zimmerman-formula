-- JLS1: from the printed numbers (jls1_grade.out) to the words and the card tallies, per candidate and footing.
-- Certifies the bookkeeping only, not the numbers, the physics, the data or the code.
-- Words: 1 CLOSES BOTH, 2 CLOSES ONE (G11a), 3 CLOSES ONE (G13a), 4 MOVES, 5 DOES NOT MOVE, 0 NOT EVALUABLE.
-- Moves: G11a group logA changes in 1e-6 dex (line 20000); G13a Z_out change in 1e-6 (line 200000).
def bigD (n : Int) : Bool := decide (20000 ≤ n.natAbs)
def bigZ (n : Int) : Bool := decide (200000 ≤ n.natAbs)
def anyB : List Bool → Bool | [] => false | b :: t => b || anyB t
def word (ctl p11 p13 : Bool) (m : List Int) (dz : Int) : Nat :=
  if !ctl then 0 else if p11 && p13 then 1 else if p11 then 2 else if p13 then 3
  else if anyB (m.map bigD) || bigZ dz then 4 else 5
def cnt (k : Nat) : List Nat → Nat | [] => 0 | x :: t => (if x = k then 1 else 0) + cnt k t
def tally (c : List Nat) : List Nat := [cnt 0 c, cnt 1 c, cnt 2 c, cnt 3 c]
def m_c0_canonical : List Int := [0, 0, 0, 0, 0]
def card_c0_canonical : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c0_alt : List Int := [0, 0, 0, 0, 0]
def card_c0_alt : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c1_canonical : List Int := [0, 0, 0, 0, 0]
def card_c1_canonical : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c1_alt : List Int := [0, 0, 0, 0, 0]
def card_c1_alt : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c2_canonical : List Int := [0, 0, 0, 0, 0]
def card_c2_canonical : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c2_alt : List Int := [0, 0, 0, 0, 0]
def card_c2_alt : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c3_canonical : List Int := [-32, -39, -42, -43, -43]
def card_c3_canonical : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c3_alt : List Int := [-32, -39, -42, -43, -43]
def card_c3_alt : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c4_canonical : List Int := [102, -1195, -5106, -19244, -82980]
def card_c4_canonical : List Nat := [0, 0, 3, 0, 0, 0, 3, 3, 0, 1, 1, 1, 1, 1, 0, 2, 2]
def m_c4_alt : List Int := [55, -1084, -4603, -17374, -75388]
def card_c4_alt : List Nat := [0, 0, 3, 0, 0, 0, 3, 3, 0, 1, 1, 1, 1, 1, 0, 2, 2]
def m_c5_canonical : List Int := [0, 0, 0, 0, 0]
def card_c5_canonical : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c5_alt : List Int := [0, 0, 0, 0, 0]
def card_c5_alt : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c6_canonical : List Int := [0, 0, 0, 0, 0]
def card_c6_canonical : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c6_alt : List Int := [-4, 168, -139, -5068, -3772]
def card_c6_alt : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 2, 2]
def m_c7_canonical : List Int := [0, 0, 0, 0, 0]
def card_c7_canonical : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c7_alt : List Int := [0, 0, 0, 0, 0]
def card_c7_alt : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
def m_c8_canonical : List Int := [5, 67, -597, -6739, -11422]
def card_c8_canonical : List Nat := [0, 0, 3, 0, 0, 0, 3, 3, 0, 1, 1, 1, 1, 1, 0, 2, 2]
def m_c8_alt : List Int := [-4, 168, -139, -5068, -3772]
def card_c8_alt : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 2, 2]
theorem words_0 : word true false false m_c0_canonical (0) = 5 ∧ tally card_c0_canonical = [11, 5, 2, 0] ∧ word true false false m_c0_alt (0) = 5 ∧ tally card_c0_alt = [10, 5, 2, 0] ∧ word true false false m_c1_canonical (0) = 5 ∧ tally card_c1_canonical = [10, 5, 2, 0] ∧ word true false false m_c1_alt (0) = 5 ∧ tally card_c1_alt = [10, 5, 2, 0] ∧ word true false false m_c2_canonical (-11) = 5 ∧ tally card_c2_canonical = [10, 5, 2, 0] ∧ word true false false m_c2_alt (-11) = 5 ∧ tally card_c2_alt = [10, 5, 2, 0] := by decide
theorem words_1 : word true false false m_c3_canonical (-882) = 5 ∧ tally card_c3_canonical = [10, 5, 2, 0] ∧ word true false false m_c3_alt (-838) = 5 ∧ tally card_c3_alt = [10, 5, 2, 0] ∧ word true false true m_c4_canonical (-2415577) = 3 ∧ tally card_c4_canonical = [7, 5, 2, 3] ∧ word true false true m_c4_alt (-2073810) = 3 ∧ tally card_c4_alt = [7, 5, 2, 3] ∧ word false false false m_c5_canonical (0) = 0 ∧ tally card_c5_canonical = [10, 5, 2, 0] ∧ word false false false m_c5_alt (0) = 0 ∧ tally card_c5_alt = [10, 5, 2, 0] := by decide
theorem words_2 : word false false false m_c6_canonical (0) = 0 ∧ tally card_c6_canonical = [10, 5, 2, 0] ∧ word false false true m_c6_alt (-2078232) = 0 ∧ tally card_c6_alt = [11, 4, 2, 0] ∧ word false false false m_c7_canonical (0) = 0 ∧ tally card_c7_canonical = [10, 5, 2, 0] ∧ word false false false m_c7_alt (0) = 0 ∧ tally card_c7_alt = [10, 5, 2, 0] ∧ word false false true m_c8_canonical (-2408934) = 0 ∧ tally card_c8_canonical = [7, 5, 2, 3] ∧ word false false true m_c8_alt (-2078232) = 0 ∧ tally card_c8_alt = [11, 4, 2, 0] := by decide
