import QW4S14B_Boundary

/-!
# Twin T3 — the outer-face bound stripped of its completing input

C5 with the `L²` field term removed: the face-value bound is asserted from derivative data
alone.  This twin must fail to compile: the claim is false for constant profiles (zero
derivative, non-zero face difference), and the `L²` term is precisely the completing input
that makes the trace certificate work.

Lane QW4_S14B_DOMAIN, 2026-12-11.  Information only; adopts nothing; changes no gate word.
-/

noncomputable section
open MeasureTheory Set intervalIntegral
open scoped Interval ENNReal

namespace QW4.S14B

theorem twin_trace_without_l2 {u u' v v' : ℝ → ℂ} {a b : ℝ} (ha : 0 < a) (hab : a < b)
    (hu : ∀ x ∈ uIcc a b, HasDerivAt u (u' x) x)
    (hv : ∀ x ∈ uIcc a b, HasDerivAt v (v' x) x)
    (hu' : Continuous u') (hv' : Continuous v') (hcu : Continuous u) (hcv : Continuous v) :
    ‖u b - v b‖ ^ 2 ≤ 2 * (b - a) * (∫ x in a..b, ‖u' x - v' x‖ ^ 2) := by
  have h := outer_face_trace_bound ha hab hu hv hu' hv' hcu hcv
  linarith [h]

end QW4.S14B

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
