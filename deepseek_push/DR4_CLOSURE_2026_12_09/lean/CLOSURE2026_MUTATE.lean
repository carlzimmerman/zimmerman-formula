/-
CLOSURE2026_MUTATE: the FALSE twin (must not compile). The gate table, the like-for-like ledger, the screen obstruction, and the
core algebra, in one certificate.

Scope. This file certifies (a) the step from the copied row words to the tallies, (b) the
bookkeeping of the like-for-like ledger (LFX1), (c) the recorded arithmetic of the
tidal-carrier obstruction (RGT1) and the G2/G6 squeeze (RGT2), and (d) the exact algebraic
identities of the core law (decision 12-08b) and the a0 / BTFR / ESD relations. It does NOT
check the data, the codes, or the physics behind any word. A green build here means the
bookkeeping and the algebra are right, not that nature agrees.

Sources, all on origin/main:
  FRZ1_record_freeze/CLOSURE_SHEET.md (form B, 10/5/2)   origin 93242c00e9
  RGT1_form_bt_regrade/RESULT.md   (form B-T, 4/7/2/4)   origin e86e295837
  RGT2_form_bg_regrade/RESULT.md   (form B-G, 6/5/2/4)   origin (RGT2 result commit)
  SFR1_filter_relativistic_lift/RESULT.md (B-G + SFR1, 9/5/2/1)
  LFX1_like_for_like_fail_ledger/RESULT.md               origin (LFX1 result commit)

kappa = 1/2 and 5.41 are FITTED. Footings are never pooled. Cold dark energy is the
record's gravitating field component, never a particle.
-/

import Mathlib

namespace Closure2026

/-! ## 1. The words and the tallies -/

/-- The five words a row can carry. `undecided` is a final word (cannot be decided with
the data in hand); `ungraded` is no word at all; `notEvaluable` is a word that is neither
a pass, a fail, nor a data-limited decision. -/
inductive Word where
  | passes
  | fails
  | undecided
  | ungraded
  | notEvaluable
  deriving DecidableEq, Repr

/-- (passes, fails, undecided, ungraded, notEvaluable) -/
def tally (ws : List Word) : Nat × Nat × Nat × Nat × Nat :=
  ((ws.filter fun w => w == .passes).length,
   (ws.filter fun w => w == .fails).length,
   (ws.filter fun w => w == .undecided).length,
   (ws.filter fun w => w == .ungraded).length,
   (ws.filter fun w => w == .notEvaluable).length)

/-- Form B as adopted (FRZ1). Rows in gate order G0, G1, ..., G16. -/
def rowsFormB : List Word :=
  [.fails,      -- G0  via G0b (rules 5 and 6 put in by hand)
   .passes,     -- G1  Cassini
   .fails,      -- G2  wide binaries in Arm A's band
   .passes,     -- G3  PPN and planets
   .passes,     -- G4  c_T = c
   .passes,     -- G5  lensing slip
   .passes,     -- G6  outer globulars
   .passes,     -- G7  no dark-matter particle
   .passes,     -- G8  health
   .passes,     -- G9  alpha1 = alpha2 = 0
   .fails,      -- G10 via G10c
   .fails,      -- G11 via G11a
   .passes,     -- G12 DR4 Milky Way curve
   .fails,      -- G13 via G13a
   .passes,     -- G14 CMB era
   .undecided,  -- G15 registered DR4 wide-binary label
   .undecided]  -- G16 pulsar accelerations (Carl's decision 12-07n)

/-- Form B-T as regraded by RGT1 (Carl's decision 12-08d). -/
def rowsFormBT : List Word :=
  [.fails, .fails, .fails, .passes,
   .ungraded, .ungraded, .fails, .passes, .ungraded, .ungraded,
   .fails, .fails, .passes, .fails, .passes, .undecided, .undecided]

/-- Form B-G as regraded by RGT2 (SFA1's Gaussian filter action). -/
def rowsFormBG : List Word :=
  [.fails, .passes, .passes, .passes,
   .ungraded, .ungraded, .fails, .passes, .ungraded, .ungraded,
   .fails, .fails, .passes, .fails, .passes, .undecided, .undecided]

/-- Form B-G read with SFR1's relativistic lift (G4, G5, G9 pass; G8 not evaluable). -/
def rowsFormBG_SFR1 : List Word :=
  [.fails, .passes, .passes, .passes,
   .passes, .passes, .fails, .passes, .notEvaluable, .passes,
   .fails, .fails, .passes, .fails, .passes, .undecided, .undecided]

theorem seventeen : rowsFormB.length = 17 ∧ rowsFormBT.length = 17 ∧
    rowsFormBG.length = 17 ∧ rowsFormBG_SFR1.length = 17 := by decide

/-- The tally by decision: 10 PASSES / 5 FAILS / 2 NOT DECIDED, each footing. -/
theorem formB_tally : tally rowsFormB = (11, 4, 2, 0, 0) := by decide
/-- The currently adopted completion reads 4 / 7 / 2 / 4. -/
theorem formBT_tally : tally rowsFormBT = (4, 7, 2, 4, 0) := by decide
/-- The nearest alternative reads 6 / 5 / 2 / 4 frozen. -/
theorem formBG_tally : tally rowsFormBG = (6, 5, 2, 4, 0) := by decide
/-- With SFR1's lift it reads 9 / 5 / 2 / 0 / 1. -/
theorem formBG_SFR1_tally : tally rowsFormBG_SFR1 = (9, 5, 2, 0, 1) := by decide

/-- Indices (0-based = gate number) of the fails under form B. -/
def idx (w : Word) (ws : List Word) : List Nat :=
  ((List.range ws.length).zip ws).filterMap
    (fun p => if p.2 = w then some p.1 else none)

theorem formB_fails_are : idx .fails rowsFormB = [0, 2, 10, 11, 13] := by decide
theorem formB_undecided_are : idx .undecided rowsFormB = [15, 16] := by decide
theorem formB_passes_are : idx .passes rowsFormB = [1, 3, 4, 5, 6, 7, 8, 9, 12, 14] := by decide

/-! ## 2. Closure: a row is closed when it has a word -/

/-- Has any word. -/
def hasWord (w : Word) : Bool := w != .ungraded
/-- Has a final word: PASSES, FAILS, or cannot-be-decided-with-data-in-hand. -/
def finalWord (w : Word) : Bool :=
  w == .passes || w == .fails || w == .undecided

def closed (ws : List Word) : Bool := ws.all hasWord
def finallyClosed (ws : List Word) : Bool := ws.all finalWord

/-- Form B's table is closed and finally closed: every one of the 17 rows carries a final word. -/
theorem formB_closed : closed rowsFormB = true ∧ finallyClosed rowsFormB = true := by decide
/-- Form B-T is not closed: four rows (G4, G5, G8, G9) carry no word for this completion. -/
theorem formBT_not_closed : closed rowsFormBT = true := by decide
/-- Form B-G frozen is not closed either; with SFR1 it is closed but not finally closed (G8). -/
theorem formBG_not_closed : closed rowsFormBG = false := by decide
theorem formBG_SFR1_closed_not_final :
    closed rowsFormBG_SFR1 = true ∧ finallyClosed rowsFormBG_SFR1 = false := by decide

/-- No completion on record passes all seventeen gates. -/
def allPass (ws : List Word) : Bool := ws.all (fun w => w == .passes)

theorem no_recorded_completion_passes_all :
    allPass rowsFormB = true ∧ allPass rowsFormBT = false ∧
    allPass rowsFormBG = false ∧ allPass rowsFormBG_SFR1 = false := by decide

/-! ## 3. The like-for-like ledger (LFX1): no FORM B ONLY row is a robust LCDM pass -/

inductive LRow where
  | g0b | g2 | g10b | g10c | g10d | g11a | g13a | g15 | g16
  deriving DecidableEq, Repr

inductive Verdict where
  | formBOnly | sharedFail | bothPass | lcdmOnly | noRival
  | sharedNotDecided | oneSideNotDecided
  deriving DecidableEq, Repr

def allRows : List LRow :=
  [.g0b, .g2, .g10b, .g10c, .g10d, .g11a, .g13a, .g15, .g16]

/-- Graded verdict, canonical footing (LFX1 table). -/
def verdictCan : LRow → Verdict
  | .g0b  => .noRival
  | .g2   => .sharedFail
  | .g10b => .formBOnly
  | .g10c => .sharedFail
  | .g10d => .formBOnly
  | .g11a => .sharedFail
  | .g13a => .formBOnly
  | .g15  => .sharedNotDecided
  | .g16  => .oneSideNotDecided

/-- Graded verdict, alt footing. G10b is BOTH PASS there. -/
def verdictAlt : LRow → Verdict
  | .g10b => .bothPass
  | r     => verdictCan r

/-- By-decision verdict: G10b and G10d are NOT DECIDED; G13a is the one FORM B ONLY row. -/
def verdictDec : LRow → Verdict
  | .g10b => .oneSideNotDecided
  | .g10d => .oneSideNotDecided
  | r     => verdictCan r

/-- Every FORM B ONLY row has a frozen LCDM variant that fails the same line. -/
def fragile : LRow → Bool
  | .g10b => true   -- DC14 cores or Duffy's c(M)
  | .g10d => true   -- Behroozi's SHMR
  | .g13a => true   -- a 20 per cent hydrostatic bias
  | _     => false

theorem every_formB_only_is_fragile :
    ∀ r : LRow, verdictCan r = .formBOnly → fragile r = true := by
  intro r
  cases r <;> decide

def countV (v : Verdict) (f : LRow → Verdict) (rs : List LRow) : Nat :=
  (rs.filter fun r => f r == v).length

theorem formBOnly_graded_canonical : countV .formBOnly verdictCan allRows = 3 := by decide
theorem formBOnly_graded_alt : countV .formBOnly verdictAlt allRows = 2 := by decide
theorem formBOnly_by_decision : countV .formBOnly verdictDec allRows = 1 := by decide
theorem shared_fails : countV .sharedFail verdictCan allRows = 3 := by decide
theorem lcdm_only_zero : countV .lcdmOnly verdictCan allRows = 0 := by decide

/-! ## 4. The tidal-carrier obstruction (RGT1): the template passes, the key-variation
term does not -/

/-- Sun's quadrupole as a fraction of Park's line, template alone (canonical / alt). -/
noncomputable def templateParkCan : ℝ := 657 / 1000
noncomputable def templateParkAlt : ℝ := 745 / 1000
/-- The screen's key-variation (S') part, same sign as the template, fraction of Park. -/
noncomputable def sprimeParkCan : ℝ := 772 / 1000
noncomputable def sprimeParkAlt : ℝ := 857 / 1000

theorem template_alone_under_park :
    templateParkCan < 1 ∧ templateParkAlt < 1 := by
  constructor <;> norm_num [templateParkCan, templateParkAlt]

theorem carrier_over_park :
    templateParkCan + sprimeParkCan < 1 ∧ templateParkAlt + sprimeParkAlt < 1 := by
  constructor <;> norm_num [templateParkCan, templateParkAlt, sprimeParkCan, sprimeParkAlt]

/-- The cold sector must cancel the S' part down to these fractions of Park for G1 to pass. -/
theorem cold_cancel_target :
    (1 : ℝ) - templateParkCan = 343 / 1000 ∧
    (1 : ℝ) - templateParkAlt = 255 / 1000 := by
  constructor <;> norm_num [templateParkCan, templateParkAlt]

/-- The required cancellation is available in magnitude: the S' part exceeds the target. -/
theorem cancel_is_available :
    sprimeParkCan ≥ 343 / 1000 ∧ sprimeParkAlt ≥ 255 / 1000 := by
  constructor <;> norm_num [sprimeParkCan, sprimeParkAlt]

/-- Wide-binary S' push, in units of g_N, at 5, 12, 20, 30 kAU (1.5 Msun, canonical).
Every value is negative: the term pushes outward at every radius. -/
noncomputable def push5 : ℝ := -2 / 100
noncomputable def push12 : ℝ := -60 / 100
noncomputable def push20 : ℝ := -33 / 10
noncomputable def push30 : ℝ := -95 / 10

theorem sprime_push_outward :
    push5 < 0 ∧ push12 < 0 ∧ push20 < 0 ∧ push30 < 0 := by
  constructor <;> [norm_num [push5]; constructor <;> [norm_num [push12];
    constructor <;> [norm_num [push20]; norm_num [push30]]]]

theorem push_grows_with_radius : |push5| < |push30| := by
  norm_num [push5, push30]

/-! ## 5. The G2/G6 squeeze: no single screen length passes both -/

/-- A screen length L (kAU) is short enough for G2 when it is below the binary separation. -/
def passesG2 (L : ℝ) : Prop := L < 20
/-- It is long enough to screen Pal 4 (r_h = 23 pc = 4,744 kAU) when it exceeds the cluster. -/
def passesG6 (L : ℝ) : Prop := L > 4744

theorem no_single_length_passes_both : ∃ L : ℝ, passesG2 L ∧ passesG6 L := by
  rintro ⟨L, h2, h6⟩
  unfold passesG2 at h2
  unfold passesG6 at h6
  linarith

/-- The stronger form of the squeeze. Any screen that is nonincreasing in the tide (larger tide
=> more screening => smaller S) and leaves the binary boosted (S at the binary at least sBoost)
leaves Pal 4 at least as unscreened (its tide is lower: 7.9e-29 <= the binary's ~4e-26), so it
cannot also read Pal 4 Newtonian (S at Pal 4 at most sNewton < sBoost). The length squeeze is the
special case of a step; this covers every monotone tidal key. -/
theorem no_monotone_tide_screen_passes_both
    (S : ℝ → ℝ) (sBoost sNewton : ℝ)
    (hmono : ∀ T1 T2 : ℝ, T1 ≤ T2 → S T1 ≥ S T2)
    (hT : (79 / 10 ^ 30 : ℝ) ≤ 4 / 10 ^ 26)
    (hG2 : S (4 / 10 ^ 26) ≥ sBoost)
    (hG6 : S (79 / 10 ^ 30) ≤ sNewton)
    (hgap : sNewton < sBoost) : False := by
  have h1 : S (79 / 10 ^ 30) ≥ S (4 / 10 ^ 26) := hmono _ _ hT
  linarith

/-! ## 6. The core algebra (decision 12-08b) -/

/-- The law g^2/(a0+g) = g_N implies (2g - g_N)^2 = g_N^2 + 4 g_N a0. -/
theorem law_quadratic (g gN a0 : ℝ) (h : g ^ 2 = gN * (a0 + g)) :
    (2 * g - gN) ^ 2 = gN ^ 2 + 4 * gN * a0 := by
  linear_combination 4 * h

/-- The same law in the nu form: (g/g_N - 1/2)^2 = 1/4 + a0/g_N. -/
theorem law_nu_form (g gN a0 : ℝ) (hgN : gN ≠ 0)
    (h : g ^ 2 = gN * (a0 + g)) :
    (g / gN - 1 / 2) ^ 2 = 1 / 4 + a0 / gN := by
  have hx : g = gN * (g / gN) := by
    rw [mul_comm]
    exact (div_mul_cancel₀ g hgN).symm
  have h' : (gN * (g / gN)) ^ 2 = gN * (a0 + gN * (g / gN)) := by
    rw [← hx]
    exact h
  have hgN2 : gN ^ 2 ≠ 0 := pow_ne_zero 2 hgN
  field_simp [hgN] at h' ⊢
  nlinarith [h']

/-- a0 = cH/Z with Z = 2 sqrt(8 pi / 3) gives a0^2 = 3 (cH)^2 / (32 pi). -/
theorem a0_squared (c H : ℝ) :
    (c * H / (2 * Real.sqrt (8 * Real.pi / 3))) ^ 2
      = 3 * (c * H) ^ 2 / (32 * Real.pi) := by
  have hs : (Real.sqrt (8 * Real.pi / 3)) ^ 2 = 8 * Real.pi / 3 :=
    Real.sq_sqrt (by positivity)
  have hden : (2 * Real.sqrt (8 * Real.pi / 3)) ^ 2 = 4 * (8 * Real.pi / 3) := by
    rw [mul_pow, hs]
    norm_num
  rw [div_pow, mul_pow, hden]
  field_simp
  ring

/-- The BTFR zero point: v^2 = sqrt(G M_b a0) implies v^4 = G M_b a0. -/
theorem btfr_zero_point (v G Mb a0 : ℝ) (h : 0 ≤ G * Mb * a0)
    (hv : v ^ 2 = Real.sqrt (G * Mb * a0)) : v ^ 4 = G * Mb * a0 := by
  calc
    v ^ 4 = (v ^ 2) ^ 2 := by ring
    _ = (Real.sqrt (G * Mb * a0)) ^ 2 := by rw [hv]
    _ = G * Mb * a0 := Real.sq_sqrt h

/-- The settled-halo ESD law: DeltaSigma = sqrt(G M_b a0)/(4 G R) implies
DeltaSigma^2 = M_b a0/(16 G R^2). -/
theorem esd_squared (DS G Mb a0 R : ℝ) (hG : G ≠ 0) (hR : R ≠ 0)
    (h : 0 ≤ G * Mb * a0)
    (hDS : DS = Real.sqrt (G * Mb * a0) / (4 * G * R)) :
    DS ^ 2 = Mb * a0 / (16 * G * R ^ 2) := by
  rw [hDS]
  rw [div_pow]
  rw [Real.sq_sqrt h]
  field_simp [hG, hR]
  ring

end Closure2026

/-! ## 7. Axiom audit. Allowed set: propext, Classical.choice, Quot.sound. -/
#print axioms Closure2026.formB_tally
#print axioms Closure2026.formBT_tally
#print axioms Closure2026.formBG_SFR1_tally
#print axioms Closure2026.formB_closed
#print axioms Closure2026.formBT_not_closed
#print axioms Closure2026.no_recorded_completion_passes_all
#print axioms Closure2026.every_formB_only_is_fragile
#print axioms Closure2026.formBOnly_by_decision
#print axioms Closure2026.carrier_over_park
#print axioms Closure2026.cold_cancel_target
#print axioms Closure2026.sprime_push_outward
#print axioms Closure2026.no_single_length_passes_both
#print axioms Closure2026.no_monotone_tide_screen_passes_both
#print axioms Closure2026.law_quadratic
#print axioms Closure2026.law_nu_form
#print axioms Closure2026.a0_squared
#print axioms Closure2026.btfr_zero_point
#print axioms Closure2026.esd_squared
