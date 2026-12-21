-- MUTATE TWIN (must FAIL to compile): one PASSES cell planted in the adopted G2 map.
-- RHOC2 lane G2: the G2 / G15 slice of the word tables, as finite maps. Bookkeeping only: no numbers, no physics.
-- Adopted map: closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md lines 121-125 (G15) and
-- 146-148, 314-315 (G2), with Carl's decision 2026-12-09b item 2 (G2-R: a Newton-side D15 retires G2).
-- QW13 map (registered 2026-12-13, NOT adopted): qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG/FROZEN_CRITERIA.md
-- lines 322-331 (G2) and 344-354 (G15; its LAW_FIRST split by |z_N| < 2 is folded into PASSES here, an upper bound).
-- Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

-- One D15 outcome per footing. `screenedIn` / `screenedOut`: SCREENED_EXCLUDED with gamma_hat inside / outside
-- Arm A's band. `noLabel` covers UNDECIDED, UNDECIDED_GATE, UNDECIDED_ROBUSTNESS, GUARD_ZONE, SUB_NEWTON_NO_VERDICT.
-- `noD15` is today.
inductive Outcome where
  | lawFirst | screenedIn | screenedOut | both | noLabel | noD15
  deriving DecidableEq, Repr

inductive W where
  | PASSES | FAILS | RETIRED | CBD | WAITS
  deriving DecidableEq, Repr

def allOutcomes : List Outcome := [.lawFirst, .screenedIn, .screenedOut, .both, .noLabel, .noD15]

-- adopted (form B's row)
def g2Adopted : Outcome → W
  | .lawFirst => .RETIRED
  | .screenedIn => .PASSES   -- PLANTED (MUTATE): the QW13 row-6 cell, not in the adopted text
  | .screenedOut | .both => .FAILS
  | .noLabel | .noD15 => .FAILS

def g15Adopted : Outcome → W
  | .lawFirst => .PASSES
  | .screenedIn | .screenedOut | .both => .FAILS
  | .noLabel | .noD15 => .CBD

-- QW13's unadopted DR5 table
def g2QW13 : Outcome → W
  | .lawFirst | .both => .FAILS
  | .screenedIn => .PASSES
  | .screenedOut | .noLabel | .noD15 => .WAITS

def g15QW13 : Outcome → W
  | .lawFirst => .PASSES
  | .screenedIn | .screenedOut | .both => .FAILS
  | .noLabel | .noD15 => .WAITS

theorem outcomes_complete : ∀ o : Outcome, o ∈ allOutcomes := by
  intro o; cases o <;> decide

-- (1) the adopted table has no PASSES cell for G2: every outcome reads FAILS or RETIRED.
theorem adopted_no_g2_pass : ∀ o : Outcome, g2Adopted o ≠ .PASSES := by
  intro o; cases o <;> decide

theorem adopted_g2_fails_or_retired : ∀ o : Outcome, g2Adopted o = .FAILS ∨ g2Adopted o = .RETIRED := by
  intro o; cases o <;> decide

-- (2) today (no D15) G2 reads FAILS.
theorem adopted_today : g2Adopted .noD15 = .FAILS := rfl

-- (3) no outcome gives G2 and G15 both PASSES, under either table.
theorem adopted_no_joint_pass : ∀ o : Outcome, ¬ (g2Adopted o = .PASSES ∧ g15Adopted o = .PASSES) := by
  intro o; cases o <;> decide

theorem qw13_no_joint_pass : ∀ o : Outcome, ¬ (g2QW13 o = .PASSES ∧ g15QW13 o = .PASSES) := by
  intro o; cases o <;> decide

-- (4) under QW13 the only G2 PASSES is a band-side label inside the band, and then G15 FAILS on the same sample.
theorem qw13_g2_pass_iff : ∀ o : Outcome, g2QW13 o = .PASSES ↔ o = .screenedIn := by
  intro o; cases o <;> decide

theorem qw13_g2_pass_forces_g15_fail : ∀ o : Outcome, g2QW13 o = .PASSES → g15Adopted o = .FAILS := by
  intro o; cases o <;> decide

-- (5) the two tables disagree on a Newton-side D15: adopted G2-R (RETIRED) against QW13's G2-K (FAILS).
theorem tables_disagree_newton_side : g2Adopted .lawFirst ≠ g2QW13 .lawFirst := by decide
