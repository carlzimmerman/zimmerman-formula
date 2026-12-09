/-
CHARGE_TOP_MUTATE: the false twin of CHARGE_TOP.lean.

Every theorem below is the *negation* of a theorem in the clean file --- the claims the lane
exists to refute: that a topological label fixes the charge, that a discrete symmetry can select
an amplitude, that the winding energy is (3/2)-free, that the mirror share is 5.4, that a fixed
(mu, w) admits two radii, that the CJ1 bound runs the other way.

This file MUST fail to compile.  `lake env lean CHARGE_TOP_MUTATE.lean` exits 1.
-/
import Mathlib

namespace ChargeTopMutate

/-- FALSE: the charge IS a function of the topological label at fixed phase. -/
theorem charge_IS_a_function_of_topology (mu T : ℝ) (hmu : mu ≠ 0) :
    ∃ F : ℝ → ℝ, ∀ s : ℝ, 0 < s → s ^ 2 * mu = F T := by
  refine ⟨fun _ => mu, ?_⟩
  intro s hs
  norm_num

/-- FALSE: a multiplicative symmetry with a nonzero fixed point is `s -> 2s`. -/
theorem homog_sym_fixed_is_two (f : ℝ → ℝ)
    (hf : ∀ lam s : ℝ, 0 < lam → 0 < s → f (lam * s) = lam * f s)
    (v : ℝ) (hv : 0 < v) (hfv : f v = v) :
    ∀ s : ℝ, 0 < s → f s = 2 * s := by
  intro s hs
  have hlam : 0 < s / v := div_pos hs hv
  have h := hf (s / v) v hlam hv
  rw [div_mul_cancel₀ s hv.ne', hfv] at h
  rw [h]
  ring

/-- FALSE: the winding energy is `w^2/(mu R)^2`, without the 3/2. -/
theorem winding_energy_wrong (s w mu R : ℝ) (hs : s ≠ 0) (hmu : mu ≠ 0) (hR : R ≠ 0) :
    (2 * Real.pi * s ^ 2 * w ^ 2 * R) /
        ((4 / 3 : ℝ) * Real.pi * s ^ 2 * mu ^ 2 * R ^ 3)
      = w ^ 2 / (mu * R) ^ 2 := by
  field_simp
  ring

/-- FALSE: the exact mirror share is 5.407. -/
theorem mirror_share_wrong (mp : ℝ) (hmp : mp ≠ 0) : (1 : ℝ) * mp / mp = 5.407 := by
  field_simp

/-- FALSE: a pointwise symmetry of the potential can double the amplitude. -/
theorem potential_symmetry_is_doubling (mu s : ℝ) (f : ℝ → ℝ) (hmu : mu ≠ 0)
    (h : mu ^ 2 * (f s) ^ 2 = mu ^ 2 * s ^ 2) : f s = 2 * s := by
  have h2 : (f s) ^ 2 = s ^ 2 := by
    have hm2 : (0 : ℝ) < mu ^ 2 := by positivity
    nlinarith
  nlinarith

/-- FALSE: a genuine scaling has a fixed point at `s > 0`. -/
theorem scaling_has_fixed_point (c s : ℝ) (hs : 0 < s) (hc : c ≠ 1) : c * s = s := by
  linarith

/-- FALSE: a fixed `(mu, w)` admits two distinct radii. -/
theorem two_radii (mu w R1 R2 : ℝ) (hmu : mu ≠ 0) (hR1 : R1 ≠ 0) (hR2 : R2 ≠ 0)
    (h1 : mu = w / R1) (h2 : mu = w / R2) : R1 ≠ R2 := by
  intro h
  rw [h] at h1
  linarith

/-- FALSE: the CJ1 bound runs the other way. -/
theorem cj1_radius_flipped (mu0 w R : ℝ) (hmu0 : 0 < mu0) (hR : 0 < R)
    (h : mu0 ≤ w / R) : w / mu0 ≤ R := by
  linarith

end ChargeTopMutate
