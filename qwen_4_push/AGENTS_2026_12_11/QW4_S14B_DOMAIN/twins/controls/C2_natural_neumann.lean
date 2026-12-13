import QW4S14B_Boundary

/-!
# Control C2 — T2 with the mutation undone

The true C6 (natural Neumann at the free inner face): compiles by invoking the lane's
theorem under the criteria's hypotheses.

Lane QW4_S14B_DOMAIN, 2026-12-11.  Information only; adopts nothing; changes no gate word.
-/

noncomputable section
open MeasureTheory Set intervalIntegral
open scoped Interval ENNReal

namespace QW4.S14B

theorem control_natural_neumann
    {a b : ℝ} (ha : 0 < a) (hab : a < b)
    {u u' u'' f : ℝ → ℂ}
    (hderiv : ∀ r ∈ uIcc a b, HasDerivAt u (u' r) r)
    (hderiv2 : ∀ r ∈ uIcc a b, HasDerivAt u' (u'' r) r)
    (hcu' : ContinuousOn u' (uIcc a b)) (hcu'' : ContinuousOn u'' (uIcc a b))
    (hf : Continuous f)
    (hel : ∀ r ∈ uIcc a b, 2 * r * u' r + r ^ 2 * u'' r = - (r ^ 2 * f r))
    (hweak : ∀ (v v' : ℝ → ℂ), (∀ r ∈ uIcc a b, HasDerivAt v (v' r) r) →
      ContinuousOn v (uIcc a b) → ContinuousOn v' (uIcc a b) → v b = 0 →
      ∫ r in a..b, r ^ 2 * u' r * v' r = ∫ r in a..b, r ^ 2 * f r * v r) :
    u' a = 0 :=
  natural_neumann ha hab hderiv hderiv2 hcu' hcu'' hf hel hweak

end QW4.S14B

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
