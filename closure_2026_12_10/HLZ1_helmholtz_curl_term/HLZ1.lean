-- HLZ1: words of FROZEN_CRITERIA.md section 4 from the run's numbers (shifts x 1e4 dex, rounded).
-- NEGLIGIBLE if every |s| < 200; MATERIAL if some -s >= need; else BOUNDED. MW: by the 3-sigma crossing.
inductive W | negligible | bounded | material deriving DecidableEq, Repr
def absI (x : Int) : Int := if x < 0 then -x else x
def word (ss : List Int) (need : Int) : W :=
  if ss.all (fun s => absI s < 200) then W.negligible
  else if ss.any (fun s => decide (-s >= need)) then W.material else W.bounded
def wordRms (d : Int) (margin : Int) : W :=
  if absI d < 200 then W.negligible else if d >= margin then W.material else W.bounded
def wordMW (s dA dQ : Int) : W :=
  if absI s < 200 then W.negligible else if decide (dA >= 300) != decide (dQ >= 300) then W.material else W.bounded
-- crossing arithmetic: the HUD median Delta -0.507 (canonical) reaches the -0.10 line iff -S_A >= 0.407
theorem hud_cross_can (s : Int) : (-5070 - s >= -1000) ↔ (-s >= 4070) := by omega
theorem hud_cross_alt (s : Int) : (-5450 - s >= -1000) ↔ (-s >= 4450) := by omega
theorem agc_cross_can (s : Int) : (-8370 - s >= -1000) ↔ (-s >= 7370) := by omega
theorem agc_cross_alt (s : Int) : (-8760 - s >= -1000) ↔ (-s >= 7760) := by omega
theorem sparc_canonical : wordRms (19) (97) = W.negligible := by decide
theorem sparc_alt : wordRms (21) (102) = W.negligible := by decide
theorem hud_canonical : word [(-64), (-59), (-67), (43), (-255)] (4070) = W.bounded := by decide
theorem hud_alt : word [(-65), (-60), (-68), (43), (-257)] (4450) = W.bounded := by decide
theorem agc_canonical : word [(22), (32), (-2), (69), (-112)] (7370) = W.negligible := by decide
theorem agc_alt : word [(22), (32), (-2), (69), (-113)] (7760) = W.negligible := by decide
theorem mw_canonical : wordMW (3) (202) (204) = W.negligible := by decide
theorem mw_alt : wordMW (4) (391) (394) = W.negligible := by decide
