import DRV1.Phantom

/-!
# DRV1.Lensing — light from the null potential phi + psi (step S11)

Lane DRV1. Weak-field metric ds^2 = -(1 + 2 Psi) dt^2 + (1 - 2 Phi) dx^2. PREMISE P-lensing: light bends by the
gradient of the null potential Phi + Psi (geometric optics in the weak field; a literature result, NOT FORMALIZED here).
PREMISE P-noslip: the traceless field equation carries no scalar term, Phi = Psi (L279's (T); MUT2 erratum E3 asks that
lensing be graded from the candidate's own Phi + Psi).

* `lensing_equals_dynamics` (re-proof of L279): with Phi = Psi the lensing potential (Phi + Psi)/2 is the dynamical Psi.
* `lensing_accel_is_law`, `lensing_mass`: in spherical symmetry the lensing acceleration is the law's g, and the lensing
  mass r^2 g / G is nu M = M + M_ph: the phantom lenses as mass.
* `conformal_linear`, `conformal_cancel` (MUT2 erratum E1): a conformal factor 1 + 2 delta shifts Psi -> Psi + delta and
  Phi -> Phi - delta at linear order, so Phi + Psi is unchanged: a conformally coupled fifth force moves matter, not light.
* `null_cone_conformal`: exactly (all orders), a conformal rescaling Omega^2 g (Omega != 0) has the same null vectors.
-/

namespace DRV1

theorem lensing_equals_dynamics {Ψ Φ : ℝ} (hT : Φ = Ψ) : (Φ + Ψ) / 2 = Ψ := by rw [hT]; ring

/-- spherical: if the dynamical acceleration dPsi/dr is the law's g and Phi = Psi, the lensing acceleration is g -/
theorem lensing_accel_is_law {dΨ dΦ gN a0 : ℝ} (hdyn : dΨ = nuB (gN / a0) * gN) (hT : dΦ = dΨ) :
    (dΦ + dΨ) / 2 = nuB (gN / a0) * gN := by rw [hT, hdyn]; ring

/-- the lensing mass r^2 g_lens / G equals nu M = M + M_ph (the phantom lenses as mass) -/
theorem lensing_mass {G M r a0 : ℝ} (hG : 0 < G) (hr : 0 < r) :
    r ^ 2 * (nuB (G * M / r ^ 2 / a0) * (G * M / r ^ 2)) / G = M + (nuB (G * M / r ^ 2 / a0) - 1) * M := by
  field_simp; ring

/-- MUT2 erratum E1 at linear order: (1 + 2 Psi)(1 + 2 delta) = 1 + 2 (Psi + delta) + O(2), and
    (1 - 2 Phi)(1 + 2 delta) = 1 - 2 (Phi - delta) + O(2): the second-order remainders are explicit -/
theorem conformal_linear (Ψ Φ δ : ℝ) :
    (1 + 2 * Ψ) * (1 + 2 * δ) = 1 + 2 * (Ψ + δ) + 4 * Ψ * δ ∧
    (1 - 2 * Φ) * (1 + 2 * δ) = 1 - 2 * (Φ - δ) - 4 * Φ * δ := by
  constructor <;> ring

/-- ... so the null potential is unchanged -/
theorem conformal_cancel (Ψ Φ δ : ℝ) : (Ψ + δ) + (Φ - δ) = Ψ + Φ := by ring

/-- exact: a conformally rescaled metric has the same null cone -/
theorem null_cone_conformal {Ω q : ℝ} (hΩ : Ω ≠ 0) : Ω ^ 2 * q = 0 ↔ q = 0 := by
  constructor
  · intro h; exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero 2 hΩ)
  · intro h; rw [h, mul_zero]

end DRV1
