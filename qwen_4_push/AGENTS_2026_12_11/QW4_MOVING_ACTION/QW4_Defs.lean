import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

/-!
# QW4 definitions: the frozen premise separation for the moving spherical lane

Lane QW4_MOVING_ACTION (qwen_4_push wave 2026-12-11), Task 1 of
qwen_4_push/instructions_from_astra/01_TASKS.md. Information only; adopts nothing; changes
no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

FROZEN (FROZEN_CRITERIA.md section 2, committed alone first, 6d219c5136): chart and clock
normalisation x^0 = ct, x = r/r_M with r_M^2 = G M / a0, tau = t sqrt(a0/r_M), K = 4 pi G;
the snapshot premise family H1-H6; the six-row numeric target. This file freezes the
SEPARATION the criteria require: measured inputs, fitted constants and postulates live in
three distinct structures; none of them carries a field equation or a gate conclusion, and
the fitted/postulate structures are used in no proof of this lane.

Scope note (mid-run rescope, recorded in DEPARTURES.md): after this criteria commit,
astra_63_push/MOVING_CRITERIA.md and Moving.lean (commits 1e140e2024, d8af70267a) assigned
the fixed-time h,p slice variation and its composition with Astra63.Unheld.snapshot to
ASTRA (Astra63.Moving.actionToInfall). This lane does not duplicate that target; the
covariant derivation here connects TO it through the slice dictionary reported in
qw4_covariant_lift.py (B9) and REPORT.md.
-/

noncomputable section
namespace QW4

/-! ## 1. Measured inputs (kept apart from everything else) -/

/-- One grid row of the certificate input: node parameters of
closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz at log10 M_b = 10.75,
z = 0.3 (mode 1 at this node), with the adopted SI convention MPC = 3.0857e22 m and the
conditional benchmark mu = 198/Mpc (MKV1). These are MEASURED/CONVENTION inputs: this lane
certifies rational enclosures of them (qw4_enclose.py); it derives nothing from them.
The footing flag keeps the two footings separate; they are never pooled. -/
structure MeasuredRowInputs where
  canonicalFoot : Bool    -- true: a0 = 9.3603e-11 m/s^2; false: a0 = 1.1312e-10 m/s^2
  variant : String        -- "c", "m" or "p"
  X : ℚ
  xs : ℚ
  xta : ℚ
  xf : ℚ
  rM : ℚ
  mt : ℚ
  xset : ℚ
  Cin : ℚ
  CRs : ℚ
  tJunction : ℚ

/-- The certified values of the six rows live in QW4_MOVING_ACTION_results.json, produced
by the rerunnable script qw4_enclose.py; nothing here asserts a numeric value. -/
def measuredRows : List MeasuredRowInputs := []

/-! ## 2. Fitted constants (FITTED, never derived; used in no proof of this lane) -/

/-- kappa = 1/2, the share 5.41 and L* are FITTED (standing rule). They appear in no
theorem of this lane; the structure exists so the separation is enforced by typing. -/
structure FittedConstants where
  kappa : ℚ
  share : ℚ
  lStar : ℚ
  kappa_is_half : kappa = 1 / 2

def fittedRecord : FittedConstants :=
  { kappa := 1 / 2, share := 541 / 100, lStar := 0, kappa_is_half := by norm_num }

/-! ## 3. Postulates (pending screen selection; used in no proof of this lane) -/

/-- P14: gamma = 0 in the last steps. P16: the second postulate of the standing list.
Both are POSTULATES pending screen selection. The covariant lift of this lane omits the
gamma-suppressed terms -gamma_L F(Pi) (form B, JSS1 MEMBERS.md:14) under P14 and records
the omission as a named departure; neither postulate is proved or adopted here. -/
structure Postulates where
  P14_gamma_zero : Prop
  P16 : Prop

/-- Documentation carrier: no postulate is instantiated anywhere in this lane. -/
theorem postulatesRecord_exists : Nonempty Postulates :=
  ⟨{ P14_gamma_zero := True, P16 := True }⟩

end QW4

/-!
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/
