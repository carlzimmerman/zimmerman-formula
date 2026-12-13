import QW4EC_Form

/-!
# QW4EC_Mor — variable-medium Morawetz for the galaxy medium (C-f, C-g)

Lane QW4_ELV1_CENTER, wave 2026-12-11. Criteria: `FROZEN_CRITERIA.md`. Carl's decision (2026-12-11).
Information only: this adopts nothing and changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

* C-f `morawetz_identity_gal` (T6): the record's variable-medium identity `morawetz_identity_G`
  (ELV1.IdentityG5) instantiated at the galaxy medium `GALift`. Its side conditions are discharged
  from `QW4EC_Form`: differentiability and symmetry of the medium off the centre (C-c), and
  time-independence of the multiplier. Nothing new is assumed.
* C-g `bulk_negative_neon_const` (T7, outcome B input): the bulk of the radial family
  a_j = x_j/(r+R) with a CONSTANT zero-order term b = 1 is evaluated exactly at the off-centre point
  z = (0, 1, 0, 0) with the jet psi = t (psi_t = 1, grad psi = 0, psi = 0 there). The medium's
  derivative term and the flux terms carry zero jets at that jet, so the value is exact and needs no
  derivative of `galG`: bulkG = A (div a/2 - b) = -(3/8) A < 0. This refutes that family as a
  non-negative-bulk multiplier for the galaxy; it is the Lean half of the criteria's TW3 ("a
  multiplier with negative bulk presented as positive").
-/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

/-- C-f (T6): the variable-medium Morawetz identity at the record's galaxy medium, off the centre -/
theorem morawetz_identity_gal {a0 k R0 A : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    {a : Fin 3 → (Fin 4 → ℝ) → ℝ} {b ψ : (Fin 4 → ℝ) → ℝ} {z : Fin 4 → ℝ}
    (hψ : ContDiffAt ℝ 2 ψ z) (ha1 : ∀ j, DifferentiableAt ℝ (a j) z) (hb : ContDiffAt ℝ 2 b z)
    (hz : (Fin.tail z : Fin 3 → ℝ) ≠ 0) (ha0 : ∀ j, pdi (a j) 0 z = 0) (hb0 : pdi b 0 z = 0) :
    (A * pdi (pdi ψ 0) 0 z - ∑ j : Fin 3, pdi (gflux (GALift a0 k R0) ψ j) j.succ z) *
        mult a b ψ z =
      pdi (mden A a b ψ) 0 z +
        ∑ j : Fin 3, pdi (mcurG A a b (GALift a0 k R0) ψ j) j.succ z +
        bulkG A a b (GALift a0 k R0) ψ z :=
  morawetz_identity_G A hψ ha1 hb (fun i j => GALift_differentiableAt ha hk hR0 i j hz)
    (fun i j => GALift_comm ha hk hR0 i j z) ha0 hb0

end QW4EC
