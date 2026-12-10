import DRV1.Rules

/-!
# DRV1.Hierarchy — the cold species' truncated moment hierarchy (addendum A2, item (v), S13d)

Lane DRV1, addendum A2 (criteria FROZEN_CRITERIA_A2.md, origin fedeb9a3b6). The moment hierarchy of a species with
velocity parameter v = q k / eps (Ma-Bertschinger's form), truncated at l_max (m_(l_max + 1) = 0), in conformal
Newtonian gauge:
  delta' = -theta + 3 phi',  theta' = -H theta + k^2 psi + v k (m_0-coupling) - v k m_2-coupling,
  m_l' = v k / (2 l + 1) (l m_(l-1) - (l + 1) m_(l+1))   for 2 <= l <= l_max.
* `cold_moments_frozen`: at v = `vClock` = 0 every m_l' with 2 <= l <= l_max vanishes, for every l_max;
  `cold_moments_stay_zero`: so moments that start at zero stay zero.
* `cold_reduction`: the l = 0, 1 equations are then CDM's exactly (`cdm_reduction`'s right sides).
NOT CLAIMED: the photon / neutrino Boltzmann hierarchy and recombination (CLASS / CAMB numerics). The CO1 run used
compiled CLASS, whose right-hand sides cannot be extracted and compared, so COMPLETE-WITH-NUMERICS (A2 section 2)
is not awarded.
-/

namespace DRV1

/-- The cold species' velocity parameter on the clock's CDM face. -/
noncomputable def vClock : ℝ := 0

/-- The truncated hierarchy's right side for moment l (2 <= l <= lmax; m (lmax + 1) := 0). -/
noncomputable def hierRHS (v k : ℝ) (lmax : ℕ) (m : ℕ → ℝ) (l : ℕ) : ℝ :=
  v * k / (2 * l + 1) * (l * m (l - 1) - (l + 1) * (if l + 1 ≤ lmax then m (l + 1) else 0))

/-- l = 0: delta' with the velocity-dispersion coupling v k m_1-term. -/
noncomputable def hierDelta (v k theta phid m1 : ℝ) : ℝ := -theta + 3 * phid - v * k * m1

/-- l = 1: theta' with the stress coupling v^2 k^2 (delta/3 - m_2). -/
noncomputable def hierTheta (v k H theta psi delta m2 : ℝ) : ℝ :=
  -H * theta + k ^ 2 * psi + v ^ 2 * k ^ 2 * (delta / 3 - m2)

/-- At v = 0 every moment with 2 <= l <= lmax is frozen, for every lmax. -/
theorem cold_moments_frozen (k : ℝ) (lmax : ℕ) (m : ℕ → ℝ) (l : ℕ) :
    hierRHS vClock k lmax m l = 0 := by
  unfold hierRHS vClock; simp

/-- Frozen moments that start at zero stay zero. -/
theorem cold_moments_stay_zero (k : ℝ) (lmax : ℕ) (M : ℝ → ℕ → ℝ) (l : ℕ)
    (hM : ∀ t, HasDerivAt (fun s => M s l) (hierRHS vClock k lmax (M t) l) t) (h0 : M 0 l = 0) :
    ∀ t, M t l = 0 := by
  intro t
  have hd : Differentiable ℝ (fun s => M s l) := fun s => (hM s).differentiableAt
  have hz : ∀ s, deriv (fun s => M s l) s = 0 := fun s => by
    rw [(hM s).deriv, cold_moments_frozen]
  have := is_const_of_deriv_eq_zero hd hz t 0
  simpa [h0] using this

/-- The l = 0, 1 equations at v = 0 are CDM's (`cdm_reduction`'s right sides). -/
theorem cold_reduction (k H theta phid psi delta m1 m2 Q : ℝ) :
    hierDelta vClock k theta phid m1 = dDelta 0 csClock 0 H theta phid delta Q ∧
    hierTheta vClock k H theta psi delta m2 = dTheta 0 csClock 0 H k theta delta psi Q := by
  obtain ⟨h1, h2⟩ := cdm_reduction H k theta phid delta psi Q
  rw [h1, h2]; unfold hierDelta hierTheta vClock; constructor <;> ring

end DRV1
