import Mathlib
/-! OFFSET (KTN1). Energies in units a0^2/K, pull y = g/a0, polarization x = K P/a0.
Certifies algebra and inequalities only, not that any premise is true. kappa = 1/2 stays FITTED. -/
open Real
namespace OFFSET
noncomputable section
def w (x : ℝ) : ℝ := -x - log (1 - x)
def ws (y : ℝ) : ℝ := y - log (1 + y)
/-- all dark energy = rest energy: kappa^2 = 4 pi / s, and 1/2 needs s = 16 pi -/
theorem relation {k c G rho a s : ℝ} (hc : 0 < c) (hG : 0 < G) (hr : 0 < rho) (hs : 0 < s)
    (ha : a ^ 2 = k ^ 2 * c ^ 2 * (G * rho)) (h : rho * c ^ 2 = s * a ^ 2 / (4 * π * G)) :
    k ^ 2 = 4 * π / s := by
  have hp := pi_pos
  rw [ha] at h
  field_simp at h ⊢
  nlinarith [h]
/-- only the sum of a separate vacuum energy and the rest energy enters -/
theorem only_sum (V s d e : ℝ) : (V - d * e) + (s + d) * e = V + s * e := by ring
/-- dual at the matching point -/
theorem dual {x y : ℝ} (hx : x < 1) (hy : y = x / (1 - x)) : x * y - w x = ws y := by
  have h : 1 - x ≠ 0 := by linarith
  have e : 1 + y = (1 - x)⁻¹ := by rw [hy]; field_simp; ring
  have e2 : x * y = y - x := by rw [hy]; field_simp; ring
  rw [w, ws, e, log_inv, e2]; ring
theorem mirror (y : ℝ) : ws y = w (-y) := by simp [w, ws]
/-- with a rest energy s the dual is ws - s; if it is still the mirror image, s = 0 -/
theorem mirror_forces_zero {s : ℝ} (h : ∀ y : ℝ, 0 ≤ y → ws y - s = w (-y) + s) : s = 0 := by
  have := h 0 le_rfl; rw [mirror] at this; linarith
/-- complete square: s cancels -/
theorem square_blind (x y s : ℝ) : (w x + s) + (ws y - s) - x * y = w x + ws y - x * y := by ring
theorem ws_nonneg {y : ℝ} (hy : 0 ≤ y) : 0 ≤ ws y := by
  have := log_le_sub_one_of_pos (show 0 < 1 + y by linarith); unfold ws; linarith
theorem w_nonneg {x : ℝ} (hx : x < 1) : 0 ≤ w x := by
  have := log_le_sub_one_of_pos (show 0 < 1 - x by linarith); unfold w; linarith
/-- zero energy at any other polarization makes the rest energy negative or zero -/
theorem other_end_negative {x s : ℝ} (hx : x < 1) (h : w x + s = 0) : s ≤ 0 := by
  have := w_nonneg hx; linarith
/-- a0 varied as one number: the local source of 2 s is at most the pull -/
theorem global_le {x y : ℝ} (h0 : 0 ≤ y) (hx : x < 1) (h1 : 0 ≤ x) : x * y - 2 * w x ≤ y := by
  have := w_nonneg hx; nlinarith
end
end OFFSET
#print axioms OFFSET.relation
#print axioms OFFSET.only_sum
#print axioms OFFSET.dual
#print axioms OFFSET.mirror
#print axioms OFFSET.mirror_forces_zero
#print axioms OFFSET.square_blind
#print axioms OFFSET.other_end_negative
#print axioms OFFSET.global_le
