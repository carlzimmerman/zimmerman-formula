-- PRX1 MUTATE: one entry flipped (G15 LAW_FIRST_EXCLUDED: PASSES -> FAILS); table_matches_map must fail (exit 1).
-- Checks bookkeeping only (the map, the registered table, the "today" cases), not numbers or physics.

inductive W where
  | PASSES | FAILS | CBD | NOT_DECIDED | CARLS_DECISION
  deriving DecidableEq, Repr

inductive L where
  | BOTH_PASS | FORM_B_ONLY | LCDM_ONLY | SHARED_FAIL | SHARED_NOT_DECIDED
  | ONE_SIDE_NOT_DECIDED | CBD | NO_RIVAL | CARLS_DECISION | NOT_ON_LEDGER
  deriving DecidableEq, Repr

inductive Row where
  | G13a | G15 | G2 | G6 | G10c | G11a | G16 | G0b | G8
  deriving DecidableEq, Repr

inductive Case where
  -- G13a: form B side x LCDM side
  | g13a_today | g13a_bF_lF | g13a_bF_lP | g13a_bF_lC | g13a_bP_lF | g13a_bP_lP | g13a_bP_lC
  -- G15 and G2 read D15's outcome-map label
  | g15_lawfirst | g15_screened | g15_both | g15_nolabel | g15_today
  | g2_lawfirst | g2_screened | g2_both | g2_nolabel | g2_today
  -- G6 reads D6
  | g6_robust | g6_notrobust | g6_rej25_newtonok | g6_rej25_newtonrej
  -- G10c, G11a: form B x LCDM
  | g10c_bP_lP | g10c_bP_lF | g10c_bF_lP | g10c_bF_lF | g10c_today
  | g11a_bP_lP | g11a_bP_lF | g11a_bF_lP | g11a_bF_lF | g11a_split | g11a_today
  -- G16: bracket x predicted halo
  | g16_kill_hkill | g16_kill_hok | g16_surv_hkill | g16_surv_hok | g16_today
  -- no data decider
  | g0b_today | g8_today
  deriving DecidableEq, Repr

def row : Case → Row
  | .g13a_today | .g13a_bF_lF | .g13a_bF_lP | .g13a_bF_lC | .g13a_bP_lF | .g13a_bP_lP | .g13a_bP_lC => .G13a
  | .g15_lawfirst | .g15_screened | .g15_both | .g15_nolabel | .g15_today => .G15
  | .g2_lawfirst | .g2_screened | .g2_both | .g2_nolabel | .g2_today => .G2
  | .g6_robust | .g6_notrobust | .g6_rej25_newtonok | .g6_rej25_newtonrej => .G6
  | .g10c_bP_lP | .g10c_bP_lF | .g10c_bF_lP | .g10c_bF_lF | .g10c_today => .G10c
  | .g11a_bP_lP | .g11a_bP_lF | .g11a_bF_lP | .g11a_bF_lF | .g11a_split | .g11a_today => .G11a
  | .g16_kill_hkill | .g16_kill_hok | .g16_surv_hkill | .g16_surv_hok | .g16_today => .G16
  | .g0b_today => .G0b
  | .g8_today => .G8

-- like for like from the two sides' words (sections 1, 5, 6)
def lfl2 : W → W → L
  | .PASSES, .PASSES => .BOTH_PASS
  | .PASSES, .FAILS  => .LCDM_ONLY
  | .FAILS,  .PASSES => .FORM_B_ONLY
  | .FAILS,  .FAILS  => .SHARED_FAIL
  | _, _ => .CBD

def formB : Case → W
  | .g13a_today => .FAILS
  | .g13a_bF_lF | .g13a_bF_lP | .g13a_bF_lC => .FAILS
  | .g13a_bP_lF | .g13a_bP_lP | .g13a_bP_lC => .PASSES
  | .g15_lawfirst => .PASSES
  | .g15_screened | .g15_both => .FAILS
  | .g15_nolabel | .g15_today => .CBD
  | .g2_lawfirst => .CARLS_DECISION
  | .g2_screened | .g2_both | .g2_nolabel | .g2_today => .FAILS
  | .g6_robust | .g6_notrobust => .PASSES
  | .g6_rej25_newtonok | .g6_rej25_newtonrej => .FAILS
  | .g10c_bP_lP | .g10c_bP_lF => .PASSES
  | .g10c_bF_lP | .g10c_bF_lF | .g10c_today => .FAILS
  | .g11a_bP_lP | .g11a_bP_lF => .PASSES
  | .g11a_bF_lP | .g11a_bF_lF | .g11a_today => .FAILS
  | .g11a_split => .CBD
  | .g16_kill_hkill | .g16_kill_hok => .FAILS
  | .g16_surv_hkill | .g16_surv_hok | .g16_today => .NOT_DECIDED
  | .g0b_today => .FAILS
  | .g8_today => .PASSES

def lcdm : Case → W
  | .g13a_bF_lF | .g13a_bP_lF | .g10c_bP_lF | .g10c_bF_lF | .g11a_bP_lF | .g11a_bF_lF => .FAILS
  | .g13a_bF_lP | .g13a_bP_lP | .g10c_bP_lP | .g10c_bF_lP | .g11a_bP_lP | .g11a_bF_lP => .PASSES
  | _ => .CBD

def lfl : Case → L
  | .g13a_today => .CBD
  | .g13a_bF_lF => lfl2 (formB .g13a_bF_lF) (lcdm .g13a_bF_lF)
  | .g13a_bF_lP => lfl2 (formB .g13a_bF_lP) (lcdm .g13a_bF_lP)
  | .g13a_bF_lC => .CBD
  | .g13a_bP_lF => lfl2 (formB .g13a_bP_lF) (lcdm .g13a_bP_lF)
  | .g13a_bP_lP => lfl2 (formB .g13a_bP_lP) (lcdm .g13a_bP_lP)
  | .g13a_bP_lC => .CBD
  | .g15_lawfirst => .BOTH_PASS
  | .g15_screened | .g15_both => .SHARED_FAIL
  | .g15_nolabel | .g15_today => .SHARED_NOT_DECIDED
  | .g2_lawfirst => .CARLS_DECISION
  | .g2_screened | .g2_both | .g2_nolabel | .g2_today => .SHARED_FAIL
  | .g6_robust | .g6_notrobust => .BOTH_PASS
  | .g6_rej25_newtonok => .FORM_B_ONLY
  | .g6_rej25_newtonrej => .SHARED_FAIL
  | .g10c_bP_lP => lfl2 (formB .g10c_bP_lP) (lcdm .g10c_bP_lP)
  | .g10c_bP_lF => lfl2 (formB .g10c_bP_lF) (lcdm .g10c_bP_lF)
  | .g10c_bF_lP => lfl2 (formB .g10c_bF_lP) (lcdm .g10c_bF_lP)
  | .g10c_bF_lF => lfl2 (formB .g10c_bF_lF) (lcdm .g10c_bF_lF)
  | .g10c_today => .SHARED_FAIL
  | .g11a_bP_lP => lfl2 (formB .g11a_bP_lP) (lcdm .g11a_bP_lP)
  | .g11a_bP_lF => lfl2 (formB .g11a_bP_lF) (lcdm .g11a_bP_lF)
  | .g11a_bF_lP => lfl2 (formB .g11a_bF_lP) (lcdm .g11a_bF_lP)
  | .g11a_bF_lF => lfl2 (formB .g11a_bF_lF) (lcdm .g11a_bF_lF)
  | .g11a_split => .CBD
  | .g11a_today => .SHARED_FAIL
  | .g16_kill_hkill => .SHARED_FAIL
  | .g16_kill_hok => .FORM_B_ONLY
  | .g16_surv_hkill => .ONE_SIDE_NOT_DECIDED
  | .g16_surv_hok | .g16_today => .SHARED_NOT_DECIDED
  | .g0b_today => .NO_RIVAL
  | .g8_today => .NOT_ON_LEDGER

-- The registered table, transcribed from PREREG_OPEN_ROWS.md section 9 (one entry per case).
def registered : List (Case × W × L) := [
  (.g13a_today, .FAILS, .CBD),
  (.g13a_bF_lF, .FAILS, .SHARED_FAIL), (.g13a_bF_lP, .FAILS, .FORM_B_ONLY), (.g13a_bF_lC, .FAILS, .CBD),
  (.g13a_bP_lF, .PASSES, .LCDM_ONLY), (.g13a_bP_lP, .PASSES, .BOTH_PASS), (.g13a_bP_lC, .PASSES, .CBD),
  (.g15_lawfirst, .FAILS, .BOTH_PASS), (.g15_screened, .FAILS, .SHARED_FAIL), (.g15_both, .FAILS, .SHARED_FAIL),
  (.g15_nolabel, .CBD, .SHARED_NOT_DECIDED), (.g15_today, .CBD, .SHARED_NOT_DECIDED),
  (.g2_lawfirst, .CARLS_DECISION, .CARLS_DECISION), (.g2_screened, .FAILS, .SHARED_FAIL),
  (.g2_both, .FAILS, .SHARED_FAIL), (.g2_nolabel, .FAILS, .SHARED_FAIL), (.g2_today, .FAILS, .SHARED_FAIL),
  (.g6_robust, .PASSES, .BOTH_PASS), (.g6_notrobust, .PASSES, .BOTH_PASS),
  (.g6_rej25_newtonok, .FAILS, .FORM_B_ONLY), (.g6_rej25_newtonrej, .FAILS, .SHARED_FAIL),
  (.g10c_bP_lP, .PASSES, .BOTH_PASS), (.g10c_bP_lF, .PASSES, .LCDM_ONLY), (.g10c_bF_lP, .FAILS, .FORM_B_ONLY),
  (.g10c_bF_lF, .FAILS, .SHARED_FAIL), (.g10c_today, .FAILS, .SHARED_FAIL),
  (.g11a_bP_lP, .PASSES, .BOTH_PASS), (.g11a_bP_lF, .PASSES, .LCDM_ONLY), (.g11a_bF_lP, .FAILS, .FORM_B_ONLY),
  (.g11a_bF_lF, .FAILS, .SHARED_FAIL), (.g11a_split, .CBD, .CBD), (.g11a_today, .FAILS, .SHARED_FAIL),
  (.g16_kill_hkill, .FAILS, .SHARED_FAIL), (.g16_kill_hok, .FAILS, .FORM_B_ONLY),
  (.g16_surv_hkill, .NOT_DECIDED, .ONE_SIDE_NOT_DECIDED), (.g16_surv_hok, .NOT_DECIDED, .SHARED_NOT_DECIDED),
  (.g16_today, .NOT_DECIDED, .SHARED_NOT_DECIDED),
  (.g0b_today, .FAILS, .NO_RIVAL), (.g8_today, .PASSES, .NOT_ON_LEDGER)
]

def todayCases : List Case :=
  [.g13a_today, .g15_today, .g2_today, .g6_notrobust, .g10c_today, .g11a_today, .g16_today, .g0b_today, .g8_today]

-- The closure sheet's words today (CLOSURE_SHEET.md, origin 93242c00e9), each footing.
def sheetWord : Row → W
  | .G13a => .FAILS | .G15 => .CBD | .G2 => .FAILS | .G6 => .PASSES | .G10c => .FAILS
  | .G11a => .FAILS | .G16 => .NOT_DECIDED | .G0b => .FAILS | .G8 => .PASSES

def ok (e : Case × W × L) : Bool := formB e.1 == e.2.1 && lfl e.1 == e.2.2

theorem table_matches_map : registered.all ok = true := by decide
theorem table_has_39_cases : registered.length = 39 := by decide
theorem no_case_twice : (registered.map (·.1)).Nodup := by decide
theorem today_reproduces_sheet : todayCases.all (fun c => formB c == sheetWord (row c)) = true := by decide
theorem g16_never_passes : (registered.filter (fun e => row e.1 == .G16)).all (fun e => e.2.1 != .PASSES) = true := by decide
theorem g0b_g8_have_no_data_case :
    (registered.filter (fun e => row e.1 == .G0b || row e.1 == .G8)).length = 2 := by decide
