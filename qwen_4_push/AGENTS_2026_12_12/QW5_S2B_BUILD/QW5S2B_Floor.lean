import QW5S2B_Phi
import QW5S2B_Space
import QW5S2B_Energy
import QW5S2B_Poincare

/-!
# QW5_S2B_BUILD — the sharpened floor list, as definitions

The four proved modules build the completion (`QW5S2B_Space`), the exact density
(`QW5S2B_Phi`), the energy with its upper bound and coercivity (`QW5S2B_Energy`) and the
pointwise Poincare engine with the named interval inequality (`QW5S2B_Poincare`).

This module states, as `def`s and not as axioms, the exact remaining claims. Nothing here is
assumed: a `def ... : Prop` is a statement without a proof, and the REPORT prints each one as
OPEN with its name. This is the lane's floor deliverable: the O1-O9 list of QW4_S2B_WEAK is
replaced by five exact statements about a space that now exists in Lean.
-/

noncomputable section

open MeasureTheory Filter Topology

namespace QW5.S2bBuild

variable {a b : ℝ}

/-- **F4c** — midpoint gap of the record's exact density on the completion. -/
def MidpointGap (K : SOB1.Coef) (a b : ℝ) : Prop :=
  ∀ x y : H a b,
    (K.c / K.a0 ^ 2) * phidens K (x - y) ≤
      (Qfun K x + Qfun K y) / 2 - Qfun K ((1 / 2 : ℝ) • (x + y))

/-- **F4d** — strict convexity of the energy on the completion. -/
def StrictConvexQ (K : SOB1.Coef) (a b : ℝ) : Prop :=
  ∀ x y : H a b, x ≠ y → Qfun K ((1 / 2 : ℝ) • (x + y)) < (Qfun K x + Qfun K y) / 2

/-- **F4e** — weak lower semicontinuity, weak convergence stated by the duality pairing. -/
def WLSC (K : SOB1.Coef) (a b : ℝ) : Prop :=
  ∀ (x : H a b) (xn : ℕ → H a b),
    (∀ ell : H a b →L[ℝ] ℝ, Tendsto (fun n => ell (xn n)) atTop (𝓝 (ell x))) →
      Qfun K x ≤ liminf (fun n => Qfun K (xn n)) atTop

/-- **F5 (test level)** — the 1-D Poincare inequality for test functions, exact constant. -/
def PoincareTest (a b : ℝ) : Prop :=
  ∀ u : SmoothCC a b,
    (∫ x, u.1 x ^ 2 ∂(μΩ a b)) ≤ (b - a) ^ 2 * ∫ x, deriv u.1 x ^ 2 ∂(μΩ a b)

/-- **F6** — existence and uniqueness of the minimiser of `Q - ell` on the completion. -/
def ExistsUniqueMin (K : SOB1.Coef) (a b : ℝ) (ell : H a b →L[ℝ] ℝ) : Prop :=
  ∃! x : H a b, ∀ y : H a b, Qfun K x - ell x ≤ Qfun K y - ell y

/-- The frozen F5 statement is `PoincareCC` of `QW5S2B_Poincare`; recorded here so the floor
list is self-contained. -/
theorem poincareTest_iff_poincareCC (a b : ℝ) : PoincareTest a b ↔ PoincareCC a b :=
  Iff.rfl

end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
