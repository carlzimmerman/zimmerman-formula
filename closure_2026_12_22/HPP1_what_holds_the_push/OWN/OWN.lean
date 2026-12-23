import Mathlib
/-! HPP1 OWN. rho c is the weight of empty space when one constant of integration has the value c;
an added constant L shifts it. "Square at balance" means weight zero AND slope zero. -/
namespace HPP1OWN
open MeasureTheory

/-- The added constants for which ONE held constant can sit at a balance with a squared energy have measure zero. -/
theorem one_constant_square_is_null (rho rho' : ℝ → ℝ) (h : ∀ c, HasDerivAt rho (rho' c) c) :
    volume {L : ℝ | ∃ c, rho c + L = 0 ∧ rho' c = 0} = 0 := by
  have h1 : volume ((fun c => - rho c) '' {c | rho' c = 0}) = 0 := by
    refine addHaar_image_eq_zero_of_det_fderivWithin_eq_zero (μ := volume)
      (f' := fun c => ContinuousLinearMap.toSpanSingleton ℝ (-(rho' c)))
      (fun c _ => ((h c).neg.hasFDerivAt).hasFDerivWithinAt) ?_
    intro c hc
    have hc' : rho' c = 0 := hc
    have e : ContinuousLinearMap.toSpanSingleton ℝ (-(rho' c)) = 0 := by
      ext; simp [hc']
    rw [e]
    simp [ContinuousLinearMap.det]
  refine measure_mono_null ?_ h1
  rintro L ⟨c, hc, hd⟩
  exact ⟨c, hd, by simp only; linarith⟩

/-- The balance picture with its own equation e'(q) = mu: along the held family the weight has slope -q e''(q). -/
theorem held_is_linear (e e1 : ℝ → ℝ) (e2 q : ℝ) (h : HasDerivAt e (e1 q) q) (h1 : HasDerivAt e1 e2 q) :
    HasDerivAt (fun z => e z - e1 z * z) (-(q * e2)) q := by
  have := h.sub (h1.mul (hasDerivAt_id q))
  refine this.congr_deriv ?_
  simp; ring

/-- Two held constants: the energy is a square plus a remainder B(mu), and every remainder occurs, whatever L is. -/
theorem two_constants (L b k : ℝ) (hk : 0 < k) :
    (∀ q mu : ℝ, L + b*q + k/2*q^2 - mu*q = (L - (mu - b)^2/(2*k)) + k/2*(q - (mu - b)/k)^2) ∧
    (∀ B : ℝ, B ≤ L → ∃ mu : ℝ, L - (mu - b)^2/(2*k) = B) := by
  refine ⟨fun q mu => by field_simp; ring, fun B hB => ⟨b + Real.sqrt (2*k*(L - B)), ?_⟩⟩
  have : (b + Real.sqrt (2*k*(L - B)) - b)^2 = 2*k*(L - B) := by
    rw [add_sub_cancel_left, Real.sq_sqrt]; exact mul_nonneg (by positivity) (by linarith)
  rw [this]; field_simp; ring

/-- The one extra equation: over a volume v the flux gain fixes V, and every V has its flux gain. -/
theorem V_from_flux (A K v Dm : ℝ) (hA : A ≠ 0) (hK : K ≠ 0) (hv : v ≠ 0) (V dF : ℝ) :
    dF = A/K*(V - Dm)*v ↔ V = Dm + K*dF/(A*v) := by
  constructor
  · rintro rfl; field_simp; ring
  · rintro rfl; field_simp; ring

#print axioms one_constant_square_is_null
#print axioms held_is_linear
#print axioms two_constants
#print axioms V_from_flux
end HPP1OWN
