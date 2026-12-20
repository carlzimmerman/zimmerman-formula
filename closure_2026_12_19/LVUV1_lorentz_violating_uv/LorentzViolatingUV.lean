/-
LVUV1 — finite statements behind the lane (charter FROZEN_CRITERIA.md, Lean section (a)–(d)).
Physics premises enter as explicit hypotheses; no axiom declarations. Information only; frozen v3s kappa = 1/2 FITTED.

(a) z = 3 power counting: field dimensions from the kinetic terms, and every operator of the khronon + P action
    (UV terms included) has scaling dimension at most 6 (relevant or marginal).
(b) A z = 3 dispersion omega^2 = v^2 k^2 + k^6 / Lambda^4 has unbounded omega^2 / k^2: CONE1's "every mode <= c" is an
    effective-theory statement below Lambda_HL.
(c) The heavy scalar root with the flipped-sign lapse operator: if the two roots of the quadratic in omega^2 have a
    negative product, one of them is negative (a tachyon).
(d) Lambda_HL window: the transmission bound Lambda <= pi M sqrt(dc) gives Lambda^2/(pi^2 M^2) <= dc, and the frozen
    window [5.11e-3 eV, 2.419e16 eV] is non-empty.
-/
import Mathlib

namespace LVUV1

/-- (a) Time and space derivatives carry dimension 3 and 1; the measure dt d^3x carries -6. -/
def dt : ℤ := 3
def dx : ℤ := 1

/-- (a) The P kinetic term (eta/2) E_i E^i, E ~ dP/dt, must be marginal: 2([P] + 3) = 6 forces [P] = 0. -/
theorem P_dimension (p : ℤ) (h : 2 * (p + dt) = 6) : p = 0 := by
  unfold dt at h; omega

/-- (a) The shift: K_ij = (dh/dt - D N)/N with [h] = 0 forces [N_i] + 1 = 3. -/
theorem shift_dimension (n : ℤ) (h : n + dx = dt) : n = 2 := by
  unfold dt dx at h; omega

/-- (a) Operator dimensions with [h] = [N] = [P] = 0:
    K^2, R, (DR)^2, a Delta^2 a, P.D ln N, W(u), E^2, (D.P)^2 and F^2, (Delta D.P)^2 and (Delta F)^2. -/
def opDims : List ℤ := [2 * dt, 2 * dx, 6 * dx, 6 * dx, 0 + dx, 0, 2 * (0 + dt), 2 * (0 + dx), 2 * (0 + 3 * dx)]

theorem all_power_counting_renormalisable : ∀ d ∈ opDims, d ≤ 6 := by
  decide

/-- (b) For Lambda > 0 the squared phase velocity of omega^2 = v^2 k^2 + k^6/Lambda^4 exceeds any bound B. -/
theorem uv_speed_unbounded (v Λ B : ℝ) (hΛ : 0 < Λ) :
    ∃ k : ℝ, 0 < k ∧ B < (v ^ 2 * k ^ 2 + k ^ 6 / Λ ^ 4) / k ^ 2 := by
  refine ⟨Λ * (|B| + 1), by positivity, ?_⟩
  have hk : 0 < Λ * (|B| + 1) := by positivity
  have hk2 : (0 : ℝ) < (Λ * (|B| + 1)) ^ 2 := by positivity
  have hΛ4 : (0 : ℝ) < Λ ^ 4 := by positivity
  have e : (v ^ 2 * (Λ * (|B| + 1)) ^ 2 + (Λ * (|B| + 1)) ^ 6 / Λ ^ 4) / (Λ * (|B| + 1)) ^ 2
      = v ^ 2 + (|B| + 1) ^ 4 := by
    field_simp
  rw [e]
  have h1 : (1 : ℝ) ≤ |B| + 1 := by linarith [abs_nonneg B]
  have h2 : |B| + 1 ≤ (|B| + 1) ^ 4 := by
    calc |B| + 1 = (|B| + 1) ^ 1 := by ring
      _ ≤ (|B| + 1) ^ 4 := pow_le_pow_right₀ h1 (by norm_num)
  nlinarith [abs_nonneg B, le_abs_self B, sq_nonneg v]

/-- (c) Two roots with negative product: one is negative. -/
theorem flipped_sign_tachyon (W₁ W₂ : ℝ) (h : W₁ * W₂ < 0) : W₁ < 0 ∨ W₂ < 0 := by
  by_contra hc
  rcases not_or.mp hc with ⟨h1, h2⟩
  nlinarith [mul_nonneg (not_lt.mp h1) (not_lt.mp h2)]

/-- (d) The Pospelov–Shang estimate stays under dc whenever Lambda <= pi M sqrt(dc). -/
theorem transmission_bound (Λ M dc : ℝ) (hM : 0 < M) (hΛ : 0 ≤ Λ) (hdc : 0 ≤ dc)
    (h : Λ ≤ Real.pi * M * Real.sqrt dc) : Λ ^ 2 / (Real.pi ^ 2 * M ^ 2) ≤ dc := by
  have hp : 0 < Real.pi * M := by positivity
  have hsq : Λ ^ 2 ≤ (Real.pi * M * Real.sqrt dc) ^ 2 := pow_le_pow_left₀ hΛ h 2
  have e : (Real.pi * M * Real.sqrt dc) ^ 2 = Real.pi ^ 2 * M ^ 2 * dc := by
    rw [mul_pow, Real.sq_sqrt hdc]; ring
  rw [e] at hsq
  rw [div_le_iff₀ (by positivity)]
  linarith

/-- (d) The frozen window (eV) is non-empty. -/
theorem window_nonempty : ∃ Λ : ℝ, (511 / 100000 : ℝ) < Λ ∧ Λ < 2419 * 10 ^ 13 :=
  ⟨1, by norm_num, by norm_num⟩

/-- The lane's conditional statement: on the frozen inputs (premises as hypotheses), some Lambda_HL in the window keeps
    the transmitted Lorentz violation under the bound. -/
theorem conditional_window (M dc lo : ℝ) (hM : 0 < M) (hdc : 0 ≤ dc) (hlo : 0 ≤ lo)
    (hwin : lo < Real.pi * M * Real.sqrt dc) :
    ∃ Λ, lo ≤ Λ ∧ Λ ^ 2 / (Real.pi ^ 2 * M ^ 2) ≤ dc :=
  ⟨lo, le_rfl, transmission_bound lo M dc hM hlo hdc hwin.le⟩

end LVUV1
