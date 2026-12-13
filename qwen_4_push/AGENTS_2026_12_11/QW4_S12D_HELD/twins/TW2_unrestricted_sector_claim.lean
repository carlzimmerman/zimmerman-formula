/-
TW2 — MUTATED: the screened four-amplitude sector is kept while the covariant
conclusion is claimed.

The mutation states SPINE4's sector velocity relation for a GENERAL symmetric
perturbation, i.e. claims that the slow-source obstruction holds for every
polarization.  That is false: `held_witness_general` (this lane) exhibits a
zero-reaction held solution at `vx = 1/2`, `vz = 1/4`, where the claimed relation
would read `1/4 = -105/128`.  The proof below is the lane's sector proof with the
sector's component lemmas applied to a general tensor; it must fail.

Must exit non-zero with the error inside this file.
-/
import S12dCov

namespace QW4S12D

theorem tw2_unrestricted_velocity_relation (k m ρ vx vz : ℝ)
    (h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ)
    (hk : k ≠ 0) (hm : m ≠ 0) (hρ : ρ ≠ 0) (hvz : vz ≠ 0)
    (h : Held k m ρ vx vz (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33)) :
    vx ^ 2 = (2 * vz ^ 2 - 1) * (1 - vz ^ 2) := by
  have ha := stress_free_lapse_zero k m ρ vx vz h00 h01 h02 h03 h11 h12 h13 h22 h23 h33
    hk hm hvz h
  subst ha
  have h00e := h 0 0
  have h11e := h 1 1
  have h22e := h 2 2
  rw [sector_E00 (k * vz) k 0 h01 h11 h22] at h00e
  rw [sector_E11 (k * vz) k 0 h01 h11 h22] at h11e
  rw [sector_E22 (k * vz) k 0 h01 h11 h22] at h22e
  simp [dustVelocity, four] at h00e h11e h22e
  have hd : k ^ 4 * h33 = ρ * (k ^ 2 - (k * vz) ^ 2) := by
    linear_combination (k ^ 2 - (k * vz) ^ 2) * h00e + k ^ 2 * h22e
  have hprod : (ρ * k ^ 4) * (vx ^ 2 - (2 * vz ^ 2 - 1) * (1 - vz ^ 2)) = 0 := by
    linear_combination (2 * (k * vz) ^ 2 - k ^ 2) * hd - k ^ 4 * h11e
  have hzero := (mul_eq_zero.mp hprod).resolve_left (mul_ne_zero hρ (pow_ne_zero _ hk))
  linarith

end QW4S12D
