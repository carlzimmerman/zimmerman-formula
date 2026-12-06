import Mathlib
/-!
KDL1 key identities (criteria 691232003d). Units c = 1.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
These are algebraic identities only; nothing here derives kappa. No `sorry`, no `axiom`.
-/
open Real

namespace KDL1

/-- kappa^2 of the law against rho: a0^2 / (G rho). -/
noncomputable def kap2 (a0 G ρ : ℝ) : ℝ := a0 ^ 2 / (G * ρ)

/-- C5 line 1: with Lambda = 8 pi G rho, kappa^2 = 8 pi a0^2 / Lambda. -/
theorem kap2_eq (a0 G ρ : ℝ) (hG : 0 < G) (hρ : 0 < ρ) :
    kap2 a0 G ρ = 8 * π * a0 ^ 2 / (8 * π * G * ρ) := by
  unfold kap2
  have hπ : (0 : ℝ) < π := pi_pos
  field_simp

/-- kappa = 1/2 (kappa^2 = 1/4) iff a0^2 / Lambda = 1/(32 pi). -/
theorem half_iff (a0 G ρ : ℝ) (hG : 0 < G) (hρ : 0 < ρ) :
    kap2 a0 G ρ = 1 / 4 ↔ a0 ^ 2 / (8 * π * G * ρ) = 1 / (16 * π) := by
  unfold kap2
  have hπ : (0 : ℝ) < π := pi_pos
  have h1 : G * ρ ≠ 0 := by positivity
  constructor
  · intro h
    field_simp at h ⊢
    linarith
  · intro h
    field_simp at h ⊢
    nlinarith [h, hπ]

/-- C5 line 4 (G-type): a0^2 = q G rho gives kappa^2 = q. -/
theorem gtype (q G ρ a0 : ℝ) (hG : 0 < G) (hρ : 0 < ρ) (h : a0 ^ 2 = q * G * ρ) :
    kap2 a0 G ρ = q := by
  unfold kap2
  rw [h]
  field_simp

/-- C5 line 4 (K-type): a0^2 = q K rho with K = 4 pi G gives kappa^2 = 4 pi q. -/
theorem ktype (q G ρ a0 : ℝ) (hG : 0 < G) (hρ : 0 < ρ) (h : a0 ^ 2 = q * (4 * π * G) * ρ) :
    kap2 a0 G ρ = 4 * π * q := by
  unfold kap2
  rw [h]
  field_simp

/-- C6: b = r a0^2 / K and b = rho (K = 4 pi G) give kappa^2 = 4 pi / r. -/
theorem onescale (r G ρ a0 : ℝ) (hG : 0 < G) (hρ : 0 < ρ) (hr : 0 < r)
    (h : r * a0 ^ 2 / (4 * π * G) = ρ) : kap2 a0 G ρ = 8 * π / r := by
  unfold kap2
  have hπ : (0 : ℝ) < π := pi_pos
  have ha : a0 ^ 2 = 4 * π * G * ρ / r := by
    field_simp at h ⊢
    linarith
  rw [ha]
  field_simp

end KDL1
