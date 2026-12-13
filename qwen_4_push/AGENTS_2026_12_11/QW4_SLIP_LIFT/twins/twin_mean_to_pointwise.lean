import QW4LIFT_Lift

/-! Twin T1 (must FAIL). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

MUTATION: the static A variation is lifted with compact support DROPPED — only the mean (non-localising)
variation is kept — and the pointwise radial equation is claimed from it. This must fail on content:
`mean_not_pointwise` (witness `x^2 - 1/3`) shows a vanishing mean does not imply a vanishing pointwise value.
-/

noncomputable section
namespace QW4LIFT

theorem twin_mean_to_pointwise (g : ℝ → ℝ) (hg : Continuous g)
    (h : ∫ x in (0 : ℝ)..1, g x = 0) : ∀ x ∈ Set.Ioo (0 : ℝ) 1, g x = 0 := by
  intro x hx
  -- MUTATION: the mean equation is read as a pointwise equation; no pointwise information exists
  have hpt : g x = 0 := by
    have h' := h
    linarith
  exact hpt

end QW4LIFT
