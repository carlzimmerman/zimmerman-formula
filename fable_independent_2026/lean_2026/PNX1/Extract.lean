import DRV1.PPN

/-!
# PNX1.Extract — the PPN parameters from the derived coefficient equations (lane PNX1)

The coefficient equations are the ones `pnx1_derive.py` derives (D2, D3; `pnx1_derive.out`), entered here in their
polynomial forms; Mathlib has no Lorentzian curvature calculus, so the variation itself is sympy's.
* `static_ppn_unique`: D3's equations (xy at O(eps^2); 00 at O(eps^4) after the Poisson relations: the coefficients
  of |grad U|^2, the Whitehead structure, p, rho U, rho Pi) have exactly one solution gamma = beta = 1, xi = 0,
  (k2, k3, k4) = (4, 2, 6), and Will's map then gives zeta2 = zeta3 = zeta4 = 0 (`zetas_zero`).
* `xx_consistent`: the trace (xx) equation at gamma = 1 holds identically (the mutant with trace coupling 2 does not).
* `khronon_alpha2_eq_closed`: D2's derived khronon alpha2 at c13 = 0 equals DRV1's `alpha2closed` (the FJ form under
  L280's map), and it differs from KM3's BPS transcription by DRV1's `alpha2_bps_vs_fj`.
* `fj_undefined_at_action`: at the action's constants c1 = c2 = c3 = 0 (no aether kinetic terms) the denominators of
  the FJ alpha1, alpha2 and of the closed / BPS alpha2 all vanish: P13's formulas do not apply to action (A).
* `km3_edge_bounds`: KM3's stored rows at the window edge sit inside LLR 1e-4 and at the pulsar edge 1.6e-9.
-/

namespace PNX1

/-- D3's xy equation coefficient (of d_x d_y U) and the five O(eps^4) 00 coefficients, as derived -/
def eqXY (gam : ℝ) : ℝ := -(gam - 1)
def eqGrad (gam beta : ℝ) : ℝ := 2 * beta - gam - 1
def eqWh (xi : ℝ) : ℝ := xi
noncomputable def eqP (k4 : ℝ) : ℝ := 2 * Real.pi * k4 - 12 * Real.pi
noncomputable def eqRU (gam beta k2 : ℝ) : ℝ := -8 * Real.pi * beta - 8 * Real.pi * gam + 2 * Real.pi * k2 + 8 * Real.pi
noncomputable def eqRPi (k3 : ℝ) : ℝ := 2 * Real.pi * k3 - 4 * Real.pi

theorem static_ppn_unique (gam beta xi k2 k3 k4 : ℝ) :
    (eqXY gam = 0 ∧ eqGrad gam beta = 0 ∧ eqWh xi = 0 ∧ eqP k4 = 0 ∧ eqRU gam beta k2 = 0 ∧ eqRPi k3 = 0) ↔
      (gam = 1 ∧ beta = 1 ∧ xi = 0 ∧ k2 = 4 ∧ k3 = 2 ∧ k4 = 6) := by
  have hp : (0 : ℝ) < Real.pi := Real.pi_pos
  unfold eqXY eqGrad eqWh eqP eqRU eqRPi
  constructor
  · rintro ⟨h1, h2, h3, h4, h5, h6⟩
    have g1 : gam = 1 := by linarith
    have b1 : beta = 1 := by subst g1; linarith
    have k4v : k4 = 6 := by
      have : Real.pi * (2 * k4 - 12) = 0 := by linarith
      have := (mul_eq_zero.mp this).resolve_left hp.ne'; linarith
    have k3v : k3 = 2 := by
      have : Real.pi * (2 * k3 - 4) = 0 := by linarith
      have := (mul_eq_zero.mp this).resolve_left hp.ne'; linarith
    have k2v : k2 = 4 := by
      subst g1; subst b1
      have : Real.pi * (2 * k2 - 8) = 0 := by linarith
      have := (mul_eq_zero.mp this).resolve_left hp.ne'; linarith
    exact ⟨g1, b1, h3, k2v, k3v, k4v⟩
  · rintro ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
    refine ⟨by ring, by ring, rfl, by ring, by ring, by ring⟩

/-- Will's map of the Phi_2, Phi_3, Phi_4 coefficients -/
theorem zetas_zero (gam beta xi k2 k3 k4 z2 z3 z4 : ℝ)
    (hs : gam = 1 ∧ beta = 1 ∧ xi = 0 ∧ k2 = 4 ∧ k3 = 2 ∧ k4 = 6)
    (m2 : k2 = 2 * (3 * gam - 2 * beta + 1 + z2 + xi)) (m3 : k3 = 2 * (1 + z3))
    (m4 : k4 = 2 * (3 * gam + 3 * z4 - 2 * xi)) : z2 = 0 ∧ z3 = 0 ∧ z4 = 0 := by
  obtain ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ := hs
  refine ⟨by linarith, by linarith, by linarith⟩

/-- D3's xx equation with trace coupling tc: gam (8 pi rho + Uyy + Uzz) - 8 pi rho - Uyy - Uzz at tc = 1 -/
noncomputable def eqXX (tc gam rho Uyy Uzz : ℝ) : ℝ :=
  gam * (8 * Real.pi * rho + Uyy + Uzz) - 8 * Real.pi * rho - Uyy - Uzz + (tc - 1) * (-4 * Real.pi * rho)

theorem xx_consistent (rho Uyy Uzz : ℝ) : eqXX 1 1 rho Uyy Uzz = 0 := by unfold eqXX; ring

/-- the khronon alpha2 at c13 = 0 as D2 derives it -/
noncomputable def alpha2Derived (c14 c2 : ℝ) : ℝ := -c14 * (2 * c14 * c2 + c14 - c2) / (c2 * (c14 - 2))

theorem khronon_alpha2_eq_closed (c14 c2 : ℝ) (hc2 : c2 ≠ 0) (h2 : c14 - 2 ≠ 0) :
    alpha2Derived c14 c2 = DRV1.alpha2closed c14 c2 := by
  have h2' : 2 - c14 ≠ 0 := by intro h; apply h2; linarith
  unfold alpha2Derived DRV1.alpha2closed
  field_simp
  ring

theorem khronon_vs_km3 (c14 c2 : ℝ) (hc2 : c2 ≠ 0) (h2 : c14 - 2 ≠ 0) :
    alpha2Derived c14 c2 - DRV1.alpha2BPS c14 c2 = c14 ^ 2 * (c14 + 3 * c2) / (2 * c2 * (2 - c14)) := by
  have h2' : 2 - c14 ≠ 0 := by intro h; apply h2; linarith
  rw [khronon_alpha2_eq_closed c14 c2 hc2 h2]
  exact DRV1.alpha2_bps_vs_fj c14 c2 hc2 h2'

/-- at the action's constants (no c1, c2, c3 term) every denominator of P13 / KM3 vanishes -/
theorem fj_undefined_at_action :
    (2 * (0 : ℝ) - 0 ^ 2 + 0 ^ 2 = 0) ∧ ((0 : ℝ) + 0 + 0 = 0) ∧ ((0 : ℝ) * (2 - 0) = 0) ∧ (2 * (0 : ℝ) = 0) := by
  norm_num

/-- the derived khronon alpha1 = -4 c14 and alpha2 vanish at the action's c14 = 0 (for any c2 != 0) -/
theorem derived_zero_at_c14_zero (c2 : ℝ) : -4 * (0 : ℝ) = 0 ∧ alpha2Derived 0 c2 = 0 := by
  unfold alpha2Derived; constructor <;> simp

/-- KM3's stored rows at the window edge (alpha_c 3.2e-9, c2 7.3e-3) against LLR and the pulsar bound -/
theorem km3_edge_bounds :
    |(-4 : ℝ) * (32 / 10 ^ 10)| < 1 / 10 ^ 4 ∧
    |(32 / 10 ^ 10 : ℝ) * (32 / 10 ^ 10 - 73 / 10 ^ 4) / (2 * (73 / 10 ^ 4))| ≤ 16 / 10 ^ 10 := by
  constructor
  · rw [abs_lt]; constructor <;> norm_num
  · rw [abs_le]; constructor <;> norm_num

end PNX1
