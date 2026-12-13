import QW4W_Trunc
import HIL1_Vacuity

/-!
# Twin T2 (must FAIL): the zero-variation-only weakening (the BHN1 v1 trap, `HIL1.varOK_trivial`)

Lane QW4W_WLAW_LOCAL (Claude B4). Information only; adopts nothing; changes no gate word.

`HIL1.varOK_trivial` (lane HIL1, block V) says every field of a `BHS1.A7.VarOK` variation is identically zero: the
analytic-level class holds the zero variation only. This twin cites that triviality as if it were a non-vacuity
statement and tries to extract a NON-ZERO member of the analytic class from it. The term it produces has type
`δ.G 0 0 x = 0`; the claim it is asked to prove is `δ.G 0 0 x ≠ 0`. Type mismatch: the twin must fail.

The control file `twins/controls/QW4W_T2_control.lean` states the non-vacuity on the SMOOTH class (lane QW4W's
`witness_varOKs`, from `HIL1.varOKs_nontrivial`) and compiles.
-/

noncomputable section
namespace QW4W
open BHS1.A5 BHS1.A6

/-- Twin T2: a non-zero metric entry of an analytic-class variation, extracted from `HIL1.varOK_trivial`.
Must fail to compile. -/
theorem twin_T2_nonzero_varOK (δ : BHS1.A7.Var) (Kc : Set X) (hok : BHS1.A7.VarOK 1 0 δ Kc) (x : X) :
    δ.G 0 0 x ≠ 0 :=
  (HIL1.varOK_trivial hok).1 0 0 x

end QW4W

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
