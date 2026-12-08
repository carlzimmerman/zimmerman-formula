-- MUTATE twin of G10bd.lean. G10b (canonical) and G10d by the owner's decision 2026-12-08a: NOT DECIDED (RED TEAM); G10 still FAILS through G10c.
-- Word codes: 1 = PASSES, -1 = FAILS, 0 = NOT DECIDED. Numbers copied from rtg10_g10b.out, rtg10_g10c.out,
-- rtg10_g10d.out and qx11.out (x 1000, dex or t); nothing is recomputed. kappa = 1/2 and 5.41 FITTED.
def line : Int := 150
-- the red-team rule: FAILS at the graded value; NOT DECIDED (RED TEAM) if the statistic at -1 / 0 / +1 sigma (or
-- across the stated range) crosses the line; FAILS if it stays outside on every shift.
def redTeam (graded : Int) (shifted : List Int) : Int :=
  if graded.natAbs ≤ line.natAbs then 1
  else if shifted.any (fun x => decide (x.natAbs ≤ line.natAbs)) then 0 else -1
-- G10b canonical: graded +0.170 (bootstrap sd 0.127); inclination and distance at -1 / 0 / +1 sigma
def g10bGraded : Int := 170
def g10bInc : List Int := [470, 170, 60]
def g10bDist : List Int := [490, 170, 50]
def g10bCan : Int := redTeam g10bGraded (g10bInc ++ g10bDist)
-- G10b alt: committed PASSES at +0.090
def g10bAlt : Int := redTeam 90 []
-- G10d: Kroupa / mid / Salpeter, canonical and alt
def g10dCan : Int := redTeam 210 [210, 134, 71]
def g10dAlt : Int := redTeam 189 [189, 115, 53]
-- G10c: outer Delta of AGC 114905 at i 29 / 31 / 33, and the HUD class median at -1 / 0 / +1 sigma, against 0;
-- a row FAILS while every value stays below the line 0
def g10cRow (vals : List Int) : Int := if vals.all (fun x => decide (x < 0)) then -1 else 0
def agcCan : List Int := [-674, -727, -775]
def agcAlt : List Int := [-713, -765, -814]
def hudCan : List Int := [-917, -647, -377]
def hudAlt : List Int := [-956, -686, -416]
def g10c : Int := min (min (g10cRow agcCan) (g10cRow agcAlt)) (min (g10cRow hudCan) (g10cRow hudAlt))
def g10a : Int := 1
-- the parent row: FAILS if any sub-row FAILS
def parent (subs : List Int) : Int := if subs.any (fun x => decide (x = -1)) then -1 else if subs.all (fun x => decide (x = 1)) then 1 else 0
def g10 : Int := parent [g10a, g10bCan, g10bAlt, g10c, g10dCan, g10dAlt]

theorem g10b_canonical_graded_fails : g10bGraded.natAbs > line.natAbs := by decide
theorem g10b_canonical_not_decided : g10bCan = 0 := by decide
theorem g10b_alt_passes : g10bAlt = 1 := by decide
theorem g10d_kroupa_fails_both : (210 : Int).natAbs > line.natAbs ∧ (189 : Int).natAbs > line.natAbs := by decide
theorem g10d_not_decided_both : g10dCan = 0 ∧ g10dAlt = 0 := by decide
theorem g10c_fails : g10c = -1 := by decide
theorem g10_still_fails : g10 = -1 := by decide

-- the seventeen rows, G10 entered as the parent above; G16 NOT DECIDED by decision 12-07n
def seventeen : List Int := [-1, 1, -1, 1, 1, 1, 1, 1, 1, 1, g10, -1, 1, -1, 1, 0, 0]
def count (w : Int) (l : List Int) : Nat := (l.filter (fun x => decide (x = w))).length
theorem tally_unchanged : count 1 seventeen = 10 ∧ count (-1) seventeen = 5 ∧ count 0 seventeen = 2 := by decide

-- PLANTED FALSE: G10 read as NOT DECIDED once G10b and G10d move (it still FAILS through G10c). Must not compile.
theorem planted_g10_not_decided : g10 = 0 := by decide
