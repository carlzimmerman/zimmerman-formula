-- PRX1 addendum A2 MUTANT (must FAIL, exit 1): EC claimed to retire G2 when RAW2 reads UNDECIDED. Copy of PRX1_ADDENDUM_A2.lean: outcome logic for D15 read by two estimators,
-- the registered one (frozen pipeline + dr4_outcome_map.py) and RAW2's (co-registered).
-- Checks bookkeeping only (the map from the two labels to the G15 / G2 words under each
-- candidate rule), not numbers or physics. One footing at a time; footings never pooled.

-- A D15 label, per estimator, per footing.
--   LF   LAW_FIRST_EXCLUDED (Newton side)
--   SC   SCREENED_EXCLUDED (boost side)
--   BOTH BOTH_EXCLUDED
--   NONE UNDECIDED, guard, sub-Newton, gate, robustness, or (RAW2 only) control-offset check failed
--   NE   no reading: no D15 yet, or (RAW2 only) NOT EVALUABLE because K1, K2, K4 or K5 failed
inductive Lab where
  | LF | SC | BOTH | NONE | NE
  deriving DecidableEq, Repr

inductive Side where
  | newton | boost | none
  deriving DecidableEq, Repr

def side : Lab → Side
  | .LF => .newton
  | .SC | .BOTH => .boost
  | .NONE | .NE => .none

-- G15 for form B (PRX1 section 2 (c)) and like for like (LCDM predicts 1.000).
inductive W15 where
  | PASSES | FAILS | CBD
  deriving DecidableEq, Repr
inductive L15 where
  | BOTH_PASS | SHARED_FAIL | SHARED_NOT_DECIDED
  deriving DecidableEq, Repr

def g15 : Side → W15
  | .newton => .PASSES
  | .boost => .FAILS
  | .none => .CBD

def g15l : Side → L15
  | .newton => .BOTH_PASS
  | .boost => .SHARED_FAIL
  | .none => .SHARED_NOT_DECIDED

-- G2 for form B with Carl's adopted answer G2-R (decision 2026-12-09b, item 2).
inductive W2 where
  | FAILS | RETIRED
  deriving DecidableEq, Repr

def g2 : Side → W2
  | .newton => .RETIRED
  | _ => .FAILS

-- Candidate rules for which estimator decides (CARL'S CHOICE; ER is in force until he picks).
--   ER  registered decides; RAW2 printed beside (PRX1 item 5 as adopted)
--   EC  concordance: a data word only where both sides agree; RAW2 NE leaves the registered alone
--   EW  RAW2 decides; registered printed beside; RAW2 NE falls back to the registered
inductive Rule where
  | ER | EC | EW
  deriving DecidableEq, Repr

def decides : Rule → Lab → Lab → Side
  | .ER, reg, _ => side reg
  | .EC, reg, raw => if raw = .NE || raw = .NONE then side reg else if side reg = side raw then side reg else .none
  | .EW, reg, raw => if raw = .NE then side reg else side raw

-- The flag printed beside the word whenever the two estimators reach different sides.
def disagree (reg raw : Lab) : Bool := raw != .NE && side reg != side raw

def labs : List Lab := [.LF, .SC, .BOTH, .NONE, .NE]
def rules : List Rule := [.ER, .EC, .EW]

-- 1. Under ER the RAW2 column never changes a word.
theorem er_ignores_raw :
    labs.all (fun reg => labs.all (fun raw => decides .ER reg raw == side reg)) = true := by decide

-- 2. Under EC no word is reached that the registered estimator did not reach: EC only withholds.
theorem ec_only_withholds :
    labs.all (fun reg => labs.all (fun raw =>
      decides .EC reg raw == side reg || decides .EC reg raw == .none)) = true := by decide

-- 3. Under EC, G2 is retired only if the registered side is Newton and RAW2 is Newton or NE.
theorem ec_retires_only_on_concordance :
    labs.all (fun reg => labs.all (fun raw =>
      g2 (decides .EC reg raw) != .RETIRED ||
        (side reg == .newton && (side raw == .newton || raw == .NE)))) = true := by decide

-- 4. Under EC, G15 PASSES and G15 FAILS each need agreement (or RAW2 NE).
theorem ec_g15_word_needs_agreement :
    labs.all (fun reg => labs.all (fun raw =>
      g15 (decides .EC reg raw) == .CBD || !(disagree reg raw))) = true := by decide

-- 5. Today (no D15): every rule gives G15 CANNOT BE DECIDED and G2 FAILS, as the sheet says.
theorem today_every_rule :
    rules.all (fun r => g15 (decides r .NE .NE) == .CBD && g2 (decides r .NE .NE) == .FAILS) = true := by
  decide

-- 6. All three rules agree whenever the two estimators agree (or RAW2 is NE).
theorem rules_agree_on_concordance :
    labs.all (fun reg => labs.all (fun raw =>
      disagree reg raw || (decides .ER reg raw == decides .EC reg raw &&
                           decides .EC reg raw == decides .EW reg raw))) = true := by decide

-- 7. The DR4-shaped case (information only; DR4 is never D15): registered UNDECIDED,
--    RAW2 LAW_FIRST_EXCLUDED (RAW2's alt label as frozen, NOT ROBUST): flag up, and
--    ER and EC give CBD / FAILS, EW would retire G2.
theorem dr4_shape :
    disagree .NONE .LF = true ∧
    g15 (decides .ER .NONE .LF) = .CBD ∧ g2 (decides .ER .NONE .LF) = .FAILS ∧
    g15 (decides .EC .NONE .LF) = .CBD ∧ g2 (decides .EC .NONE .LF) = .FAILS ∧
    g2 (decides .EW .NONE .LF) = .RETIRED := by decide

-- 8. Like for like follows the same side.
theorem lfl_tracks_side :
    labs.all (fun reg => labs.all (fun raw => rules.all (fun r =>
      (g15 (decides r reg raw) == .PASSES) == (g15l (decides r reg raw) == .BOTH_PASS)))) = true := by decide
