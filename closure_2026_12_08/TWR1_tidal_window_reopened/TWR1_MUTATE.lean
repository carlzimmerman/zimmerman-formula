-- TWR1_MUTATE: canonical (i) Hees word flipped from W.inBand to W.below; must fail (exit 1).
-- TWR1: CQ1's tidal-threshold / Vainshtein screen, window without the globulars, G2 through the registered pipeline.
-- Integers: T in units of 1e-30 s^-2 (rounded); pooled gamma x 10^4 (floored); band edges x 10^4.
-- The words are re-derived by decide; G6 cells by P4R1's rule (Delta x 100, p_R x 1000).
inductive W | inBand | below | above | straddle | noWindow | notEval deriving DecidableEq, Repr
def word (ok : Bool) (lo hi : Nat) (gs : List Nat) (fl tp : Nat) : W :=
  if !ok then W.notEval else if lo > hi then W.noWindow
  else if gs.any (fun g => decide (fl ≤ g) && decide (g ≤ tp)) then W.inBand
  else if gs.all (fun g => decide (g < fl)) then W.below
  else if gs.all (fun g => decide (g > tp)) then W.above else W.straddle
inductive V | newton | formb | consistent | neither deriving DecidableEq, Repr
def cell (d : Int) (p : Int) : V := if d >= 384 then V.newton else if d <= -384 then V.formb else if p >= 50 then V.consistent else V.neither
theorem canonical_i_hees_window : (22443 : Nat) < 545071 := by decide
theorem canonical_i_hees_word : word true 22443 545071 [11343, 11374, 11612, 11887, 12074, 12249, 12387, 12424, 12487, 12606, 12637, 12687, 12674, 12674, 12612, 11787, 11787] 11614 11814 = W.below := by decide
theorem canonical_i_park_window : (22443 : Nat) < 399441 := by decide
theorem canonical_i_park_word : word true 22443 399441 [11343, 11374, 11612, 11887, 12074, 12249, 12387, 12424, 12487, 12606, 12637, 12687, 12674, 11787, 11787] 11614 11814 = W.inBand := by decide
theorem canonical_ii_hees_window : (22443 : Nat) < 545071 := by decide
theorem canonical_ii_hees_word : word true 22443 545071 [11343, 11374, 11612, 11887, 12074, 12249, 12387, 12424, 12487, 12606, 12637, 12687, 12674, 12674, 12612, 11787, 11787] 11614 11814 = W.inBand := by decide
theorem canonical_ii_park_window : (22443 : Nat) < 399441 := by decide
theorem canonical_ii_park_word : word true 22443 399441 [11343, 11374, 11612, 11887, 12074, 12249, 12387, 12424, 12487, 12606, 12637, 12687, 12674, 11787, 11787] 11614 11814 = W.inBand := by decide
theorem alt_i_hees_window : (29817 : Nat) < 478440 := by decide
theorem alt_i_hees_word : word true 29817 478440 [12262, 12287, 12524, 12712, 12918, 13031, 13137, 13237, 13318, 13381, 13393, 13368, 13356, 13318] 11917 12267 = W.inBand := by decide
theorem alt_i_park_window : (29817 : Nat) < 350613 := by decide
theorem alt_i_park_word : word true 29817 350613 [12262, 12287, 12524, 12712, 12918, 13031, 13137, 13237, 13318, 13381, 13393, 13368] 11917 12267 = W.inBand := by decide
theorem alt_ii_hees_window : (29817 : Nat) < 478440 := by decide
theorem alt_ii_hees_word : word true 29817 478440 [12262, 12287, 12524, 12712, 12918, 13031, 13137, 13237, 13318, 13381, 13393, 13368, 13356, 13318] 11917 12267 = W.inBand := by decide
theorem alt_ii_park_window : (29817 : Nat) < 350613 := by decide
theorem alt_ii_park_word : word true 29817 350613 [12262, 12287, 12524, 12712, 12918, 13031, 13137, 13237, 13318, 13381, 13393, 13368] 11917 12267 = W.inBand := by decide
theorem g6_canonical_central : cell (1509) (0) = V.newton := by decide
theorem g6_canonical_corner : cell (-92) (325) = V.consistent := by decide
theorem g6_alt_central : cell (1708) (0) = V.newton := by decide
theorem g6_alt_corner : cell (-62) (253) = V.consistent := by decide
