import DRV1.Disc
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv

/-!
# DRV1.Perturb — CMB-era perturbations (addendum A1, step S13d, gate G14)

Lane DRV1, addendum A1 (criteria FROZEN_CRITERIA_A1.md, origin eb88293e48).
* `dDelta`, `dTheta`: the linear fluid equations (conformal Newtonian gauge, constant w) of a component with
  equation of state w, sound speed c_s^2 and a linear coupling eps Q. `cdm_reduction`: at w = 0, c_s^2 = `csClock`
  = 0 and eps = 0 they are CDM's exactly (delta' = -theta + 3 phi', theta' = -H theta + k^2 psi).
* `pressure_bound`: with 0 <= c_s^2 <= 1e-9 (L297's cold face) the pressure term is at most 1e-9 k^2 |delta|.
* `y_gating_linear`: the Y-gated coupling (0 + eps h)^2 - 0 has zero first derivative in eps at the background, so
  the linear coupling vanishes; `gated_equations` then are the uncoupled ones.
* `poisson_source`, `omega_share`: the Poisson source is rho_b (delta_b + X delta_c), and the cold reference is CDM
  with omega_c = X omega_b.
* `eds_growing`, `eds_decaying`: t^(2/3) and t^(-1) solve delta'' + (4/(3t)) delta' - (2/(3t^2)) delta = 0, t > 0.
RESIDUAL: the photon / neutrino Boltzmann hierarchy, recombination and the line-of-sight projection (CLASS / CAMB
numerics; Mathlib has no existence theory for the infinite ODE hierarchy and no spherical Bessel functions), and
the fit of X itself (5.41 FITTED).
-/

namespace DRV1

/-- delta' for a fluid (w, c_s^2) with linear coupling eps Q. -/
noncomputable def dDelta (w cs2 eps H theta phid delta Q : ℝ) : ℝ :=
  -(1 + w) * (theta - 3 * phid) - 3 * H * (cs2 - w) * delta + eps * Q

/-- theta' for a fluid (w, c_s^2) with linear coupling eps Q (constant w). -/
noncomputable def dTheta (w cs2 eps H k theta delta psi Q : ℝ) : ℝ :=
  -H * (1 - 3 * w) * theta + cs2 / (1 + w) * k ^ 2 * delta + k ^ 2 * psi + eps * Q

/-- The clock dust's sound speed on the CDM face. -/
noncomputable def csClock : ℝ := 0

/-- At w = 0, c_s^2 = csClock, eps = 0 the equations are CDM's exactly. -/
theorem cdm_reduction (H k theta phid delta psi Q : ℝ) :
    dDelta 0 csClock 0 H theta phid delta Q = -theta + 3 * phid ∧
    dTheta 0 csClock 0 H k theta delta psi Q = -H * theta + k ^ 2 * psi := by
  unfold dDelta dTheta csClock; constructor <;> ring

/-- The pressure term for 0 <= c_s^2 <= 1e-9 (w = 0). -/
theorem pressure_bound (cs2 k delta : ℝ) (h0 : 0 ≤ cs2) (h1 : cs2 ≤ 1e-9) :
    |cs2 / (1 + 0) * k ^ 2 * delta| ≤ cs2 * k ^ 2 * |delta| ∧ cs2 * k ^ 2 * |delta| ≤ 1e-9 * k ^ 2 * |delta| := by
  constructor
  · rw [add_zero, div_one, abs_mul, abs_mul, abs_of_nonneg h0, abs_of_nonneg (sq_nonneg k)]
  · exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right h1 (sq_nonneg k)) (abs_nonneg _)

/-- Y-gating: the coupling enters as (0 + eps h)^2 - 0 (Cosmo's `Y_gating`), whose eps-derivative at the
background eps = 0 is 0: there is no linear coupling. -/
theorem y_gating_linear (h : ℝ) : HasDerivAt (fun e : ℝ => (0 + e * h) ^ 2 - 0) 0 0 := by
  have : HasDerivAt (fun e : ℝ => e ^ 2 * h ^ 2) (((2 : ℕ) : ℝ) * 0 ^ (2 - 1) * 1 * h ^ 2) 0 :=
    ((hasDerivAt_id (0 : ℝ)).pow 2).mul_const (h ^ 2)
  simp only [zero_pow (by norm_num : 2 - 1 ≠ 0), mul_zero, zero_mul] at this
  convert this using 1
  funext e; ring

/-- With the linear coupling gated to zero, the equations are the uncoupled ones for any (w, c_s^2). -/
theorem gated_equations (w cs2 H k theta phid delta psi Q : ℝ) :
    dDelta w cs2 0 H theta phid delta Q = -(1 + w) * (theta - 3 * phid) - 3 * H * (cs2 - w) * delta ∧
    dTheta w cs2 0 H k theta delta psi Q = -H * (1 - 3 * w) * theta + cs2 / (1 + w) * k ^ 2 * delta + k ^ 2 * psi := by
  unfold dDelta dTheta; constructor <;> ring

/-- The Poisson source with the charge share rho_c = X rho_b. -/
theorem poisson_source (rhob rhoc X db dc : ℝ) (hX : rhoc = X * rhob) :
    rhob * db + rhoc * dc = rhob * (db + X * dc) := by rw [hX]; ring

/-- The cold reference: omega = rho h^2 / rho_100 for each component, so rho_c = X rho_b iff omega_c = X omega_b. -/
theorem omega_share (rhob rhoc X h2 r100 : ℝ) (hh : 0 < h2) (hr : 0 < r100) :
    rhoc = X * rhob ↔ rhoc * h2 / r100 = X * (rhob * h2 / r100) := by
  constructor
  · intro e; rw [e]; ring
  · intro e
    have : rhoc * h2 / r100 = (X * rhob) * h2 / r100 := by rw [e]; ring
    have h' : h2 / r100 ≠ 0 := by positivity
    have : rhoc * (h2 / r100) = (X * rhob) * (h2 / r100) := by rw [← mul_div_assoc, ← mul_div_assoc]; exact this
    exact mul_right_cancel₀ h' this

/-- The Einstein-de Sitter growth operator (H = 2/(3t), 4 pi G rho = 2/(3 t^2)). -/
noncomputable def edsOp (t d0 d1 d2 : ℝ) : ℝ := d2 + 4 / (3 * t) * d1 - 2 / (3 * t ^ 2) * d0

/-- The growing mode t^(2/3). -/
theorem eds_growing (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun s : ℝ => s ^ (2 / 3 : ℝ)) (2 / 3 * t ^ (-1 / 3 : ℝ)) t ∧
    HasDerivAt (fun s : ℝ => 2 / 3 * s ^ (-1 / 3 : ℝ)) (2 / 3 * (-1 / 3 * t ^ (-4 / 3 : ℝ))) t ∧
    edsOp t (t ^ (2 / 3 : ℝ)) (2 / 3 * t ^ (-1 / 3 : ℝ)) (2 / 3 * (-1 / 3 * t ^ (-4 / 3 : ℝ))) = 0 := by
  refine ⟨?_, ?_, ?_⟩
  · have := Real.hasDerivAt_rpow_const (p := 2 / 3) (Or.inl ht.ne')
    convert this using 2; norm_num
  · have := (Real.hasDerivAt_rpow_const (p := -1 / 3) (Or.inl ht.ne')).const_mul (2 / 3 : ℝ)
    have e : (-1 / 3 : ℝ) - 1 = -4 / 3 := by norm_num
    rw [e] at this; exact this
  · have e1 : t ^ (-1 / 3 : ℝ) = t ^ (-4 / 3 : ℝ) * t := by
      rw [← Real.rpow_add_one ht.ne']; norm_num
    have e2 : t ^ (2 / 3 : ℝ) = t ^ (-4 / 3 : ℝ) * t ^ 2 := by
      rw [← Real.rpow_natCast, ← Real.rpow_add ht]; norm_num
    unfold edsOp
    rw [e1, e2]
    field_simp
    ring

/-- The decaying mode t^(-1). -/
theorem eds_decaying (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun s : ℝ => s ^ (-1 : ℝ)) (-1 * t ^ (-2 : ℝ)) t ∧
    HasDerivAt (fun s : ℝ => -1 * s ^ (-2 : ℝ)) (-1 * (-2 * t ^ (-3 : ℝ))) t ∧
    edsOp t (t ^ (-1 : ℝ)) (-1 * t ^ (-2 : ℝ)) (-1 * (-2 * t ^ (-3 : ℝ))) = 0 := by
  refine ⟨?_, ?_, ?_⟩
  · have := Real.hasDerivAt_rpow_const (p := -1) (Or.inl ht.ne')
    convert this using 2; norm_num
  · have := (Real.hasDerivAt_rpow_const (p := -2) (Or.inl ht.ne')).const_mul (-1 : ℝ)
    have e : (-2 : ℝ) - 1 = -3 := by norm_num
    rw [e] at this; exact this
  · have e1 : t ^ (-2 : ℝ) = t ^ (-3 : ℝ) * t := by
      rw [← Real.rpow_add_one ht.ne']; norm_num
    have e2 : t ^ (-1 : ℝ) = t ^ (-3 : ℝ) * t ^ 2 := by
      rw [← Real.rpow_natCast, ← Real.rpow_add ht]; norm_num
    unfold edsOp
    rw [e1, e2]
    field_simp
    ring

end DRV1
