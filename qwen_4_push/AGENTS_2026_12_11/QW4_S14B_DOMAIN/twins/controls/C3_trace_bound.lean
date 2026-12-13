import QW4S14B_Boundary

/-!
# Control C3 — T3 with the mutation undone

The true C5 (the outer-face trace certificate with the `L²` field term restored): compiles
by invoking the lane's theorem.

Lane QW4_S14B_DOMAIN, 2026-12-11.  Information only; adopts nothing; changes no gate word.
-/

noncomputable section
open MeasureTheory Set intervalIntegral
open scoped Interval ENNReal

namespace QW4.S14B

theorem control_trace_bound {u u' v v' : ℝ → ℂ} {a b : ℝ} (ha : 0 < a) (hab : a < b)
    (hu : ∀ x ∈ uIcc a b, HasDerivAt u (u' x) x)
    (hv : ∀ x ∈ uIcc a b, HasDerivAt v (v' x) x)
    (hu' : Continuous u') (hv' : Continuous v') (hcu : Continuous u) (hcv : Continuous v) :
    ‖u b - v b‖ ^ 2 ≤
      (2 / (b - a)) * (∫ x in a..b, ‖u x - v x‖ ^ 2) +
        2 * (b - a) * (∫ x in a..b, ‖u' x - v' x‖ ^ 2) :=
  outer_face_trace_bound ha hab hu hv hu' hv' hcu hcv

end QW4.S14B

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
