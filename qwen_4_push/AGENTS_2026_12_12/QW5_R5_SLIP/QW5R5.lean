/-
QW5_R5_SLIP · QW5R5.lean — the closed-form layer of the second-order slip sector.

Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED;
footings never pooled (no footing number appears in this file).

The record's density is imported unedited: `SLP1.Erad` from closure_2026_12_11/SLP1_radial_slip.
This file proves, in Lean, the algebraic layer on which the lane's verdict rests:

  T1 `erad_closed`         Erad = 1 - Q^2 - Lam R^2 + mu^2 R^2 (1/N-1)^2 + 2 a0^2 R^2 rho(u)
  T2 `rho_zero`            rho(0) = 0
  T3 `rho_hasDerivAt`      rho'(u) = u^2 (2+u)/(1+u)^2
  T4 `rho_nonneg`          rho(u) >= 0 for u >= 0
  T5 `slip_exact`          1 - Q = r S' on the isotropic gauge R = r A
  T6 `slip_le_dSitter`     E = 0 and Lam >= 0 imply S' <= Lam R^2/(r(1+Q))
  T7 `E2_slip_form`        the second-order A-slot coefficient is 2r S2' + a source free of the
                           second-order fields
  T8 `E2_slip_only`        E2 changes between two second-order field sets only through S2'
  T9 `E2_determined`       two configurations with the same first-order data and E2 = 0 have equal S2'
  T10 `N_const_mode_ne`    the N slot on the constant mode is 2 mu^2 r^2 K, non-zero for K != 0
  T11 `E1_slip_constant`, `E1_c_eq_zero`   E1 = 2r S1' - Lam r^2, and on S1' = Lam r/2 + c/r^2 it is
                           2c/r, zero iff c = 0
  T12 `sigma_branch_false` the constant-sigma branch has no first-order solution for Lam != 0

The identification of the closed forms T7/T10/T12 with the eps-coefficients of the record's density is
exact computer algebra in qw5_slip_derive.py (K4-K7, K11) and is NOT reproved here; that is the lane's
named modulo (REPORT.md, DEPARTURES.md D2).
-/
import SLP1_Defs

noncomputable section
open Real

namespace QW5R5

/-- rho(u) = u/(1+u) - log(1+u) + u^2/2 : the exact remainder of the record's radial equation. -/
def rho (u : ℝ) : ℝ := u / (1 + u) - Real.log (1 + u) + u ^ 2 / 2

/-- Q in slots: Q = (R' + R N'/N)/A = (R N)'/(A N). -/
def Qsl (n n1 a r1 rr : ℝ) : ℝ := (r1 + rr * n1 / n) / a

/-- the second-order A-slot coefficient in closed form (the eps^2 coefficient of SLP1.Erad),
with s = S2' = Psi2' - Phi2'. -/
def E2cf (Lam mu r p1 p1p q1 q1p p2p q2p : ℝ) : ℝ :=
  2 * Lam * r ^ 2 * q1 + mu ^ 2 * r ^ 2 * p1 ^ 2 - r ^ 2 * (q1p - p1p) ^ 2
    + r * (2 * p1 * p1p + 2 * q1 * q1p) + 2 * r * (q2p - p2p)

/-- **T1**: the exact closed form of the record's radial residual. -/
theorem erad_closed (a0 Lam mu n n1 a r1 rr : ℝ)
    (ha0 : a0 ≠ 0) (hn : n ≠ 0) (ha : a ≠ 0)
    (_hu : 1 + |n1| / (a0 * n * a) ≠ 0) :
    SLP1.Erad a0 Lam mu n n1 a r1 rr
      = 1 - Qsl n n1 a r1 rr ^ 2 - Lam * rr ^ 2 + mu ^ 2 * rr ^ 2 * (1 / n - 1) ^ 2
        + 2 * a0 ^ 2 * rr ^ 2 * rho (|n1| / (a0 * n * a)) := by
  unfold SLP1.Erad Qsl rho
  field_simp
  rw [sq_abs]
  ring

/-- **T2**: rho(0) = 0. -/
theorem rho_zero : rho 0 = 0 := by
  unfold rho; norm_num

/-- **T3**: rho'(u) = u^2 (2+u)/(1+u)^2. -/
theorem rho_hasDerivAt (u : ℝ) (hu : 1 + u ≠ 0) :
    HasDerivAt rho (u ^ 2 * (2 + u) / (1 + u) ^ 2) u := by
  unfold rho
  have hlog : HasDerivAt (fun x : ℝ => Real.log (1 + x)) (1 / (1 + u)) u := by
    have h1 : HasDerivAt (fun x : ℝ => 1 + x) 1 u := (hasDerivAt_id u).const_add 1
    have h2 := h1.log (by simpa using hu)
    simpa using h2
  have hdiv : HasDerivAt (fun x : ℝ => x / (1 + x)) (1 / (1 + u) ^ 2) u := by
    have h1 : HasDerivAt (fun x : ℝ => x) 1 u := hasDerivAt_id u
    have h2 : HasDerivAt (fun x : ℝ => 1 + x) 1 u := (hasDerivAt_id u).const_add 1
    have h3 := h1.div h2 (by simpa using hu)
    have hv : (1 * (1 + u) - u * 1) / (1 + u) ^ 2 = 1 / (1 + u) ^ 2 := by ring
    rwa [hv] at h3
  have hsq : HasDerivAt (fun x : ℝ => x ^ 2 / 2) u u := by
    have h1 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * u ^ 1 * 1) u := (hasDerivAt_id u).pow 2
    have h2 := h1.div_const 2
    have hv : 2 * u ^ 1 * 1 / 2 = u := by ring
    rwa [hv] at h2
  have h := (hdiv.sub hlog).add hsq
  have hv : 1 / (1 + u) ^ 2 - 1 / (1 + u) + u = u ^ 2 * (2 + u) / (1 + u) ^ 2 := by
    field_simp
    ring
  rw [hv] at h
  exact h

/-- **T4**: rho(u) >= 0 for u >= 0 (rho rises from 0 with derivative u^2(2+u)/(1+u)^2 >= 0). -/
theorem rho_nonneg {u : ℝ} (hu : 0 ≤ u) : 0 ≤ rho u := by
  have hne : ∀ x ∈ Set.Ici (0 : ℝ), (1 + x : ℝ) ≠ 0 := by
    intro x hx
    have hx0 : (0 : ℝ) ≤ x := hx
    positivity
  have hcont : ContinuousOn rho (Set.Ici (0 : ℝ)) := by
    unfold rho
    exact ((continuousOn_id.div (continuousOn_const.add continuousOn_id) hne).sub
      (Real.continuousOn_log.comp (continuousOn_const.add continuousOn_id)
        (fun x hx => by simpa using hne x hx))).add ((continuousOn_id.pow 2).div_const 2)
  have hdiff : DifferentiableOn ℝ rho (interior (Set.Ici (0 : ℝ))) := by
    rw [interior_Ici]
    intro x hx
    have h1x : (1 + x : ℝ) ≠ 0 := by
      have hx0 : (0 : ℝ) < x := hx
      positivity
    exact (rho_hasDerivAt x h1x).differentiableAt.differentiableWithinAt
  have hderiv : ∀ x ∈ interior (Set.Ici (0 : ℝ)), 0 ≤ deriv rho x := by
    rw [interior_Ici]
    intro x hx
    have hx0 : (0 : ℝ) < x := hx
    have h1x : (1 + x : ℝ) ≠ 0 := by positivity
    rw [(rho_hasDerivAt x h1x).deriv]
    apply div_nonneg
    · positivity
    · positivity
  have hmono : MonotoneOn rho (Set.Ici (0 : ℝ)) :=
    monotoneOn_of_deriv_nonneg (convex_Ici 0) hcont hdiff hderiv
  have h0 : (0 : ℝ) ∈ Set.Ici (0 : ℝ) := Set.mem_Ici.mpr le_rfl
  have hmono' := hmono h0 (Set.mem_Ici.mpr hu) hu
  simpa [rho_zero] using hmono'

/-- **T5**: on the isotropic gauge R = r A, 1 - Q = r S' with S' = -A'/A - N'/N. -/
theorem slip_exact (n n1 a a1 r : ℝ) (hn : n ≠ 0) (_ha : a ≠ 0) :
    Qsl n n1 a (a + r * a1) (r * a) = 1 + r * (n1 / n + a1 / a) := by
  unfold Qsl
  field_simp
  ring

/-- **T6**: the sign bound. -/
theorem slip_le_dSitter (Lam mu n _a r rr Q : ℝ)
    (_hLam : 0 ≤ Lam) (_hrr : 0 ≤ rr) (hr : 0 < r) (hQ : 0 < 1 + Q)
    (hE : 1 - Q ^ 2 = Lam * rr ^ 2 - mu ^ 2 * rr ^ 2 * (1 / n - 1) ^ 2)
    (hclock : 0 ≤ mu ^ 2 * rr ^ 2 * (1 / n - 1) ^ 2) :
    (1 - Q) / r ≤ Lam * rr ^ 2 / (r * (1 + Q)) := by
  have h1 : 1 - Q ^ 2 ≤ Lam * rr ^ 2 := by linarith
  have h2 : (1 - Q) * (1 + Q) ≤ Lam * rr ^ 2 := by nlinarith
  have h3 : 1 - Q ≤ Lam * rr ^ 2 / (1 + Q) := by
    rw [le_div_iff₀ hQ]
    linarith
  calc (1 - Q) / r ≤ Lam * rr ^ 2 / (1 + Q) / r := div_le_div_of_nonneg_right h3 hr.le
    _ = Lam * rr ^ 2 / (r * (1 + Q)) := by field_simp

/-- **T7**: the second-order A-slot coefficient is the slip term 2 r S2' plus a source that does not
contain the second-order fields. -/
theorem E2_slip_form (Lam mu r p1 p1p q1 q1p s : ℝ) :
    E2cf Lam mu r p1 p1p q1 q1p 0 s
      = 2 * r * s + (2 * Lam * r ^ 2 * q1 + mu ^ 2 * r ^ 2 * p1 ^ 2
          - r ^ 2 * (q1p - p1p) ^ 2 + r * (2 * p1 * p1p + 2 * q1 * q1p)) := by
  unfold E2cf
  ring

/-- **T8**: between two second-order field sets the coefficient changes only through S2'. -/
theorem E2_slip_only (Lam mu r p1 p1p q1 q1p s s' : ℝ) :
    E2cf Lam mu r p1 p1p q1 q1p 0 s - E2cf Lam mu r p1 p1p q1 q1p 0 s' = 2 * r * (s - s') := by
  unfold E2cf
  ring

/-- **T9**: two configurations with the same first-order data and E2 = 0 have the same slip derivative. -/
theorem E2_determined (Lam mu r p1 p1p q1 q1p s s' : ℝ) (hr : r ≠ 0)
    (h : E2cf Lam mu r p1 p1p q1 q1p 0 s = 0) (h' : E2cf Lam mu r p1 p1p q1 q1p 0 s' = 0) :
    s = s' := by
  have hz : 2 * r * (s - s') = 0 := by
    have := E2_slip_only Lam mu r p1 p1p q1 q1p s s'
    linarith
  rcases mul_eq_zero.mp hz with h1 | h1
  · exact absurd h1 (by positivity)
  · exact sub_eq_zero.mp h1

/-- **T10**: the N slot on the constant mode is 2 mu^2 r^2 K, non-zero for K, mu, r non-zero. -/
theorem N_const_mode_ne (mu r K : ℝ) (hm : mu ≠ 0) (hr : r ≠ 0) (hK : K ≠ 0) :
    2 * mu ^ 2 * r ^ 2 * K ≠ 0 := by
  have h1 : mu ^ 2 ≠ 0 := pow_ne_zero 2 hm
  have h2 : r ^ 2 ≠ 0 := pow_ne_zero 2 hr
  exact mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) h1) h2) hK

/-- **T11**: E1 = 2 r S1' - Lam r^2, and on S1' = Lam r/2 + c/r^2 it is 2c/r. -/
theorem E1_slip_constant (Lam r c : ℝ) (hr : r ≠ 0) :
    2 * r * (Lam * r / 2 + c / r ^ 2) - Lam * r ^ 2 = 2 * c / r := by
  field_simp
  ring

/-- **T11b**: that first-order residual vanishes iff c = 0. -/
theorem E1_c_eq_zero (r c : ℝ) (hr : r ≠ 0) : 2 * c / r = 0 ↔ c = 0 := by
  constructor
  · intro h
    have h2 : 2 * c = 0 := by
      field_simp at h
      linarith
    linarith
  · intro h
    rw [h]
    ring

/-- **T12**: the constant-sigma branch has no first-order solution for Lam != 0: the source-free N slot
forces Phi1 constant (Phi1' = 0), and the first-order radial equation then reads -Lam r^2 = 0. -/
theorem sigma_branch_false (Lam r p1p sg : ℝ) (hLam : Lam ≠ 0) (hr : r ≠ 0) (_hsg : sg ≠ 1)
    (hE1 : 2 * r * (sg * p1p - p1p) - Lam * r ^ 2 = 0) (hp1p : p1p = 0) : False := by
  rw [hp1p] at hE1
  have h2 : Lam * r ^ 2 = 0 := by linarith
  have hr2 : r ^ 2 ≠ 0 := pow_ne_zero 2 hr
  exact mul_ne_zero hLam hr2 h2

end QW5R5
end

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
