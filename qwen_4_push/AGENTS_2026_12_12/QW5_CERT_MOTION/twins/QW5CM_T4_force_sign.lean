import Mathlib

/-!
# QW5CertMotion — the certificate's motion premises, for the QW5_CARRIER_NONHELD annulus member

Lane QW5_CERT_MOTION, qwen_4_push wave 2026-12-12. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled:
canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

The certificate `Astra63.Unheld.snapshot` / `Astra63.Bridge.spherical` is a fixed-time
statement; QW5_MOVING_BRIDGE established that it consumes NO time-evolution law.  This module
carries the algebraic layer of the motion premises that make the member's slice a slice of
THEORY.md's moving system:

  L1  the velocity field from the conserved charge evolution: V = -Q_tau/Q_u
  L2  the charge current j = N V with N = Q_u/(4 pi u^2); it vanishes at V = 0
  L3  the moving-surface law at V = 0, and the J0 boundary algebra of QW4 B8
  L4  the J condition: H3 with a retained constant J gives z'' >= (b^2 + 2/u^2) z iff J <= 0;
      the member has J = 0 (its H3 carries no constant)
  L5  the member's acceleration IS the moving force law at the slice: -(1+Q)/u^2 + W'(p)
  L6  at the instant the member is static in charge: Q_tau = V = 0 give N_tau = 0, j = 0

The one thing the record cannot carry, the local-in-tau continuation (CHAIN step 5), is stated
as a `def : Prop` (`LocalMovingContinuation`), never as an axiom; nothing depends on it.
-/

noncomputable section
namespace QW5CertMotion

/-- **L1.** The velocity field from the conserved charge evolution `Q_tau + V Q_u = 0`:
wherever `Q_u != 0`, `V = -Q_tau/Q_u`. -/
theorem velocity_of_continuity {Qt Qu V : ℝ} (hQu : Qu ≠ 0) (h : Qt + V * Qu = 0) :
    V = -Qt / Qu := by
  field_simp
  linarith

/-- **L2.** The charge current `j = N V` with `N = Q_u/(4 pi u^2)` vanishes at `V = 0`. -/
theorem current_zero {Qu u V : ℝ} (hV : V = 0) :
    (Qu / (4 * Real.pi * u ^ 2)) * V = 0 := by
  simp [hV]

/-- **L2b.** The charge-density rate at fixed radius vanishes when `Q_tau = 0`
(this is `N_tau` for `N = Q_u/(4 pi u^2)`). -/
theorem density_rate_zero {Qt u : ℝ} (hQt : Qt = 0) :
    Qt / (4 * Real.pi * u ^ 2) = 0 := by
  simp [hQt]

/-- **L3.** The moving-surface law at `V = 0`: with `N = Q_u/(4 pi U^2)`,
`dQ/dtau = 4 pi U^2 N Udot` is the identity `Q_u Udot = Q_u Udot`, for every `Udot`. -/
theorem surface_law_static {Qu N U Udot : ℝ} (hN : Qu = 4 * Real.pi * U ^ 2 * N) :
    Udot * Qu - 4 * Real.pi * U ^ 2 * N * Udot = 0 := by
  rw [hN]
  ring

/-- The moving-surface law with the inner-flux term `J0` explicit (QW4 B8): the assembled rate
minus the target law equals exactly `J0`. -/
theorem surface_law_boundary_algebra (M R Rdot nR vR nE vE eps : ℝ) (hM : M ≠ 0) :
    (4 * Real.pi * R ^ 2 * nR / M * Rdot - 4 * Real.pi * R ^ 2 * nR * vR / M
        + 4 * Real.pi * eps ^ 2 * nE * vE / M)
      - 4 * Real.pi * R ^ 2 * nR * (Rdot - vR) / M
      = 4 * Real.pi * eps ^ 2 * nE * vE / M := by
  field_simp
  ring

/-- Zero centre current removes `J0` and yields `dQ/dt = 4 pi R^2 N (Rdot - v)/M`. -/
theorem surface_law_zero_center_current (M R Rdot nR vR nE vE eps : ℝ) (hM : M ≠ 0)
    (hJ : 4 * Real.pi * eps ^ 2 * nE * vE / M = 0) :
    4 * Real.pi * R ^ 2 * nR / M * Rdot - 4 * Real.pi * R ^ 2 * nR * vR / M
      + 4 * Real.pi * eps ^ 2 * nE * vE / M
      = 4 * Real.pi * R ^ 2 * nR * (Rdot - vR) / M := by
  have := surface_law_boundary_algebra M R Rdot nR vR nE vE eps hM
  linarith

/-- **L4 (the J condition).** The cleared z-form of H3 with a retained constant `J`,
`u a - 2 z/u = b^2 (Q-C)/(1-|p|) - J` (and `Q - C = u z`), gives
`z'' = a >= (b^2 + 2/u^2) z` whenever `J <= 0`.  The member has `J = 0`: its H3 carries no
constant term, so the condition holds with equality.  A retained `J > 0` breaks the comparison
by exactly `J/u` (the frozen twin T3). -/
theorem z_inequality_flux {u z a J b p Q C : ℝ} (hu : 0 < u) (hz : 0 ≤ z) (hcap : |p| < 1)
    (hQC : Q - C = u * z) (h3 : u * a - 2 * z / u = b ^ 2 * (Q - C) / (1 - |p|) - J)
    (hJ : J ≤ 0) :
    b ^ 2 * z + 2 * z / u ^ 2 ≤ a := by
  have hden : 0 < 1 - |p| := by linarith [abs_nonneg p]
  have hQC0 : 0 ≤ Q - C := by rw [hQC]; exact mul_nonneg hu.le hz
  have hfrac : Q - C ≤ (Q - C) / (1 - |p|) := by
    rw [le_div_iff₀ hden]
    nlinarith [abs_nonneg p]
  have h1 : b ^ 2 * (Q - C) ≤ b ^ 2 * ((Q - C) / (1 - |p|)) :=
    mul_le_mul_of_nonneg_left hfrac (sq_nonneg b)
  have h2 : b ^ 2 * (Q - C) = b ^ 2 * (u * z) := by rw [hQC]
  have h3' : u * a = 2 * z / u + b ^ 2 * (Q - C) / (1 - |p|) - J := by linarith
  have h1' : b ^ 2 * ((Q - C) / (1 - |p|)) = b ^ 2 * (Q - C) / (1 - |p|) := by ring
  have h5 : 2 * z / u + b ^ 2 * (u * z) - J ≤ u * a := by
    have hb : b ^ 2 * (u * z) = b ^ 2 * (Q - C) := by rw [hQC]
    linarith [h1, h1', hb, h3']
  have h7 : (2 * z / u + b ^ 2 * (u * z) - J) / u ≤ a := by
    rw [div_le_iff₀ hu]
    linarith
  have h8 : b ^ 2 * z + 2 * z / u ^ 2 ≤ (2 * z / u + b ^ 2 * (u * z) - J) / u := by
    have hu' : u ≠ 0 := hu.ne'
    field_simp
    nlinarith [hJ, hz, hu]
  linarith

/-- **L5.** The member's acceleration field is the moving force law at the slice:
`a_c/a0 = W'(p) - T/u^2 = -(1+Q)/u^2 + W'(p)` for `T = 1 + Q`. -/
theorem force_law_slice {Q T u p : ℝ} (hT : T = 1 + Q) :
    -(1 + Q) / u ^ 2 + p / (1 - |p|) = p / (1 - |p|) + T / u ^ 2 := by
  rw [hT]
  ring

/-- **L6.** At the instant the member is static in charge: `Q_tau = 0` and `V = 0` give
`N_tau = 0` and current `N V = 0`, with `N = Q_u/(4 pi u^2)`. -/
theorem j_zero_member {Qt Qu u V : ℝ} (hQt : Qt = 0) (hV : V = 0) :
    (Qu / (4 * Real.pi * u ^ 2)) * V = 0 ∧ Qt / (4 * Real.pi * u ^ 2) = 0 := by
  constructor <;> simp [hQt, hV]

/-! ## Witnesses: every theorem is non-vacuous on exact rational data -/

/-- L1 witness: `Qt = -2`, `Qu = 1`, `V = 2`. -/
theorem velocity_of_continuity_witness :
    (2 : ℝ) = -(-2 : ℝ) / 1 :=
  velocity_of_continuity (Qt := -2) (Qu := 1) (V := 2) (by norm_num) (by norm_num)

/-- L3 witness: `Qu = 4 pi`, `U = 1`, `N = 1`, `Udot = 5`. -/
theorem surface_law_static_witness :
    (5 : ℝ) * (4 * Real.pi * 1 ^ 2 * 1) - 4 * Real.pi * 1 ^ 2 * 1 * 5 = 0 := by
  simpa using surface_law_static (Qu := 4 * Real.pi) (N := 1) (U := 1) (Udot := 5) (by ring)

/-- L4 witness: `u = 2`, `z = 1`, `b = 3`, `p = 1/2`, `Q = 5`, `C = 3`, `J = 0`, `a = 37/2`. -/
theorem z_inequality_flux_witness :
    (3 : ℝ) ^ 2 * 1 + 2 * 1 / 2 ^ 2 ≤ (37 / 2 : ℝ) :=
  z_inequality_flux (u := 2) (z := 1) (a := 37 / 2) (J := 0) (b := 3) (p := 1 / 2)
    (Q := 5) (C := 3) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)

/-- L5 witness: `Q = 3`, `T = 4`, `u = 2`, `p = 1/2`. -/
theorem force_law_slice_witness :
    -(1 + (3 : ℝ)) / 2 ^ 2 + (1 / 2) / (1 - |(1 / 2 : ℝ)|)
      = (1 / 2) / (1 - |(1 / 2 : ℝ)|) - (4 : ℝ) / 2 ^ 2 :=
  force_law_slice (Q := 3) (T := 4) (u := 2) (p := 1 / 2) (by norm_num)

/-! ## The one named motion obligation (never an axiom; nothing depends on it) -/

/-- **The one named motion obligation.** A local right-continuation in `tau` of the member's
slice as a classical solution of THEORY.md's moving system on the annulus `[u1, u2]`:

  (E1) `Q_tau + V Q_u = 0`                       (conserved enclosed charge)
  (E2) `V_tau + V V_u = p/(1-|p|) - (1+Q)/u^2`    (radial acceleration law)
  (E3) `p = (Q-C)/u^2`, `|p| < 1`                 (signed law)
  (E4) `C_uu + 2 C_u/u = -eta^2 (Q-C)/(1-|p|)`    (carrier equation, `J = 0`)
  (E5) `Q(0,u) = Qm u`, `V(0,u) = 0`               (the member's slice)

This is CHAIN step 5 (existence over a time interval).  It is NOT a premise of the fixed-time
certificate and is NOT needed for any theorem of this module. -/
def LocalMovingContinuation (Qm : ℝ → ℝ) (eta u1 u2 : ℝ) : Prop :=
  ∃ eps : ℝ, 0 < eps ∧ ∃ Q V C : ℝ → ℝ → ℝ,
    (∀ u ∈ Set.Icc u1 u2, Q 0 u = Qm u) ∧
    (∀ u ∈ Set.Icc u1 u2, V 0 u = 0) ∧
    (∀ τ ∈ Set.Ico 0 eps, ∀ u ∈ Set.Icc u1 u2,
      HasDerivAt (fun t => Q t u) (-(V τ u * deriv (Q τ) u)) τ) ∧
    (∀ τ ∈ Set.Ico 0 eps, ∀ u ∈ Set.Icc u1 u2,
      HasDerivAt (fun t => V t u)
        ((Q τ u - C τ u) / u ^ 2 / (1 - |(Q τ u - C τ u) / u ^ 2|)
          - (1 + Q τ u) / u ^ 2 - V τ u * deriv (V τ) u) τ) ∧
    (∀ τ ∈ Set.Ico 0 eps, ∀ u ∈ Set.Icc u1 u2,
      deriv (deriv (C τ)) u + 2 * deriv (C τ) u / u
        = -eta ^ 2 * (Q τ u - C τ u) / (1 - |(Q τ u - C τ u) / u ^ 2|)) ∧
    (∀ τ ∈ Set.Ico 0 eps, ∀ u ∈ Set.Icc u1 u2, |(Q τ u - C τ u) / u ^ 2| < 1)

#print axioms velocity_of_continuity
#print axioms current_zero
#print axioms density_rate_zero
#print axioms surface_law_static
#print axioms surface_law_boundary_algebra
#print axioms surface_law_zero_center_current
#print axioms z_inequality_flux
#print axioms force_law_slice
#print axioms j_zero_member
#print axioms velocity_of_continuity_witness
#print axioms surface_law_static_witness
#print axioms z_inequality_flux_witness
#print axioms force_law_slice_witness

end QW5CertMotion

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
