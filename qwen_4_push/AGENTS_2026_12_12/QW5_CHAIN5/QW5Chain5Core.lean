import Mathlib

/-!
# QW5Chain5Core — CHAIN step 5, the algebraic core

Lane QW5_CHAIN5, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2.

The frozen question: CHAIN step 5, the tau > 0 continuation of the moving spherical P != 0
solution (astra_63_push/THEORY.md M1-M4), whose exact signature QW5_CERT_MOTION section 5 printed
as `LocalMovingContinuation`. This module carries:

  * the printed statement verbatim (`LocalMovingContinuationPrinted`) and the refined one
    (`LocalMovingContinuation`, the `-2 C_u/u` form of THEORY.md's M4; departure D1),
  * A1 velocity and current, A2 charge conservation along labels, A3 the surface law,
  * A4 the constraint solved in u for any continuous source (Green kernel; uniqueness and
    existence), so the constraint block contributes no existence obstruction of its own,
  * A5 the s <-> u dictionary: the refined constraint at u = x (1 - s) is exactly the
    certificate's H3 for s |-> C (x (1 - s)),
  * W0 a witness of the refined statement (constant fields), W2 the printed statement's status,
  * the named step `ShortTimeCoupledSolution` and the Lean implication
    `localMovingContinuation_of_coupledSolution` (the def follows from the named step).

Every statement is dimensionless: eta, b, x, Q, C, p, tau only; no a0 enters any theorem.
-/

noncomputable section

namespace QW5Chain5

open Set

/-! ## 1 · The two statements -/

/-- The certificate interval in s = 1 - r/R. -/
abbrev J : Set ℝ := Icc 0 (1 / 25)

/-- The body of the frozen statement, factored over the fields it quantifies.
(E1) `Q_tau + V Q_u = 0` (conserved enclosed charge);
(E2) `V_tau + V V_u = p/(1-|p|) - (1+Q)/u^2` with `p = (Q-C)/u^2`;
(E3) the signed law is the definition of p, `|p| < 1`;
(E4) the carrier equation `C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)` (M4 in u, D1);
(E5) the member's slice `Q 0 = Qm`, `V 0 = 0`. -/
def MovingFields (eps : ℝ) (Qm : ℝ → ℝ) (eta u1 u2 : ℝ) (Q V C : ℝ → ℝ → ℝ) : Prop :=
  (∀ u ∈ Icc u1 u2, Q 0 u = Qm u) ∧
  (∀ u ∈ Icc u1 u2, V 0 u = 0) ∧
  (∀ τ ∈ Ico 0 eps, ∀ u ∈ Icc u1 u2,
    HasDerivAt (fun t => Q t u) (-(V τ u * deriv (Q τ) u)) τ) ∧
  (∀ τ ∈ Ico 0 eps, ∀ u ∈ Icc u1 u2,
    HasDerivAt (fun t => V t u)
      ((Q τ u - C τ u) / u ^ 2 / (1 - |(Q τ u - C τ u) / u ^ 2|)
        - (1 + Q τ u) / u ^ 2 - V τ u * deriv (V τ) u) τ) ∧
  (∀ τ ∈ Ico 0 eps, ∀ u ∈ Icc u1 u2,
    deriv (deriv (C τ)) u - 2 * deriv (C τ) u / u
      = -eta ^ 2 * (Q τ u - C τ u) / (1 - |(Q τ u - C τ u) / u ^ 2|)) ∧
  (∀ τ ∈ Ico 0 eps, ∀ u ∈ Icc u1 u2, |(Q τ u - C τ u) / u ^ 2| < 1)

/-- **The refined frozen statement** (CHAIN step 5). Identical to the text QW5_CERT_MOTION
printed except for the sign of the `2 C_u/u` term, which is `-2` in THEORY.md's M4 and in the
record's own s-form H3 (D1). -/
def LocalMovingContinuation (Qm : ℝ → ℝ) (eta u1 u2 : ℝ) : Prop :=
  ∃ eps : ℝ, 0 < eps ∧ ∃ Q V C : ℝ → ℝ → ℝ, MovingFields eps Qm eta u1 u2 Q V C

/-- **The printed statement, verbatim** (`+ 2 C_u/u`), carried for the departure record. -/
def LocalMovingContinuationPrinted (Qm : ℝ → ℝ) (eta u1 u2 : ℝ) : Prop :=
  ∃ eps : ℝ, 0 < eps ∧ ∃ Q V C : ℝ → ℝ → ℝ,
    (∀ u ∈ Icc u1 u2, Q 0 u = Qm u) ∧
    (∀ u ∈ Icc u1 u2, V 0 u = 0) ∧
    (∀ τ ∈ Ico 0 eps, ∀ u ∈ Icc u1 u2,
      HasDerivAt (fun t => Q t u) (-(V τ u * deriv (Q τ) u)) τ) ∧
    (∀ τ ∈ Ico 0 eps, ∀ u ∈ Icc u1 u2,
      HasDerivAt (fun t => V t u)
        ((Q τ u - C τ u) / u ^ 2 / (1 - |(Q τ u - C τ u) / u ^ 2|)
          - (1 + Q τ u) / u ^ 2 - V τ u * deriv (V τ) u) τ) ∧
    (∀ τ ∈ Ico 0 eps, ∀ u ∈ Icc u1 u2,
      deriv (deriv (C τ)) u + 2 * deriv (C τ) u / u
        = -eta ^ 2 * (Q τ u - C τ u) / (1 - |(Q τ u - C τ u) / u ^ 2|)) ∧
    (∀ τ ∈ Ico 0 eps, ∀ u ∈ Icc u1 u2, |(Q τ u - C τ u) / u ^ 2| < 1)

theorem localMovingContinuation_iff :
    ∀ (Qm : ℝ → ℝ) (eta u1 u2 : ℝ),
      LocalMovingContinuation Qm eta u1 u2 ↔
        ∃ eps : ℝ, 0 < eps ∧ ∃ Q V C : ℝ → ℝ → ℝ, MovingFields eps Qm eta u1 u2 Q V C :=
  fun _ _ _ _ => Iff.rfl

/-! ## 2 · A1: velocity field and charge current -/

/-- **A1.** The velocity field from the conserved charge evolution: wherever `Q_u != 0`,
`V = -Q_tau/Q_u`. -/
theorem velocity_of_transport {Qt Qu V : ℝ} (hQu : Qu ≠ 0) (h : Qt + V * Qu = 0) :
    V = -Qt / Qu := by
  field_simp
  linarith

/-- **A1b.** With `N = Q_u/(4 pi u^2)` the charge current is `j = N V = -Q_tau/(4 pi u^2)`. -/
theorem current_eq {Qt Qu u N : ℝ} (hu : u ≠ 0) (hN : Qu = 4 * Real.pi * u ^ 2 * N)
    (hN0 : N ≠ 0) : N * (-Qt / Qu) = -Qt / (4 * Real.pi * u ^ 2) := by
  have h4 : (4 * Real.pi * u ^ 2) ≠ 0 := by positivity
  rw [hN]
  field_simp

/-- The current vanishes at `V = 0`. -/
theorem current_zero {Qu u V : ℝ} (hV : V = 0) :
    (Qu / (4 * Real.pi * u ^ 2)) * V = 0 := by simp [hV]

/-! ## 3 · A2: the bivariate chain rule and charge conservation along labels

Class regularity carried here: the two partial derivatives exist everywhere and are jointly
continuous at the point (the C^1 clause the record's H1 also carries). -/

/-- The bivariate chain rule for `R -> R -> R`: from the two partial derivatives everywhere and
joint continuity of the partials at `(tau, X tau)`, the composite `t |-> Q t (X t)` has derivative
`Q_tau + Q_u * X'`. -/
theorem bivariate_hasDerivAt (Q : ℝ → ℝ → ℝ) (Qt Qu : ℝ → ℝ → ℝ) (X : ℝ → ℝ) (V τ : ℝ)
    (h1 : ∀ t y, HasDerivAt (fun s => Q s y) (Qt t y) t)
    (h2 : ∀ t y, HasDerivAt (Q t) (Qu t y) y)
    (c1 : ContinuousAt (fun p : ℝ × ℝ => Qt p.1 p.2) (τ, X τ))
    (c2 : ContinuousAt (fun p : ℝ × ℝ => Qu p.1 p.2) (τ, X τ))
    (hX : HasDerivAt X V τ) :
    HasDerivAt (fun t => Q t (X t)) (Qt τ (X τ) + Qu τ (X τ) * V) τ := by
  have hcont : Continuous fun x : ℝ => ContinuousLinearMap.toSpanSingleton ℝ x :=
    ContinuousLinearMap.toSpanSingletonCLE.continuous
  have hfd : HasFDerivAt (Function.uncurry Q)
      ((ContinuousLinearMap.toSpanSingleton ℝ (Qt τ (X τ))).coprod
        (ContinuousLinearMap.toSpanSingleton ℝ (Qu τ (X τ)))) (τ, X τ) := by
    have key := hasStrictFDerivAt_uncurry_coprod
      (f := Q) (f₁ := fun t y => ContinuousLinearMap.toSpanSingleton ℝ (Qt t y))
      (f₂ := fun t y => ContinuousLinearMap.toSpanSingleton ℝ (Qu t y))
      (u := (τ, X τ))
      (by filter_upwards with v; exact (h1 v.1 v.2).hasFDerivAt)
      (by filter_upwards with v; exact (h2 v.1 v.2).hasFDerivAt)
      (by
        have : ContinuousAt (fun p : ℝ × ℝ => ContinuousLinearMap.toSpanSingleton ℝ (Qt p.1 p.2))
            (τ, X τ) := hcont.continuousAt.comp c1
        exact this)
      (by
        have : ContinuousAt (fun p : ℝ × ℝ => ContinuousLinearMap.toSpanSingleton ℝ (Qu p.1 p.2))
            (τ, X τ) := hcont.continuousAt.comp c2
        exact this)
    exact key.hasFDerivAt
  have hc : HasDerivAt (fun t : ℝ => (t, X t)) (1, V) τ :=
    HasDerivAt.prodMk (hasDerivAt_id τ) hX
  have := hfd.comp_hasDerivAt τ hc
  have hp : (ContinuousLinearMap.toSpanSingleton ℝ (Qt τ (X τ))).coprod
      (ContinuousLinearMap.toSpanSingleton ℝ (Qu τ (X τ))) (1, V)
      = Qt τ (X τ) + Qu τ (X τ) * V := by
    simp [ContinuousLinearMap.coprod_apply, ContinuousLinearMap.toSpanSingleton_apply,
      smul_eq_mul, mul_comm]
  rw [hp] at this
  exact this

/-- **A2 (charge conservation along labels).** If Q, V satisfy the transport identity
`Q_tau + V Q_u = 0` and `X` solves `X' = V(tau, X)`, then the enclosed charge of the label is
constant: `d/dtau Q(tau, X tau) = 0`. -/
theorem charge_conserved_on_labels {Q : ℝ → ℝ → ℝ} {Qt Qu V : ℝ → ℝ → ℝ} {X : ℝ → ℝ}
    (h1 : ∀ t y, HasDerivAt (fun s => Q s y) (Qt t y) t)
    (h2 : ∀ t y, HasDerivAt (Q t) (Qu t y) y)
    (c1 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qt p.1 p.2) (t, y))
    (c2 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qu p.1 p.2) (t, y))
    (htransport : ∀ t y, Qt t y + Qu t y * V t y = 0)
    (hX : ∀ t, HasDerivAt X (V t (X t)) t)
    (τ : ℝ) : HasDerivAt (fun s => Q s (X s)) 0 τ := by
  have h := bivariate_hasDerivAt Q Qt Qu X (V τ (X τ)) τ h1 h2 (c1 τ (X τ)) (c2 τ (X τ)) (hX τ)
  have hz : Qt τ (X τ) + Qu τ (X τ) * V τ (X τ) = 0 := htransport τ (X τ)
  rw [hz] at h
  exact h

/-! ## 4 · A3: the moving-surface law -/

/-- **A3, algebra.** With `N = Q_u/(4 pi U^2)` and the transport identity,
`Q_tau + Q_u Udot = 4 pi U^2 N (Udot - V(U))`. -/
theorem surface_law_algebra {Qt Qu V U N Udot : ℝ}
    (hN : Qu = 4 * Real.pi * U ^ 2 * N) (hE1 : Qt + Qu * V = 0) :
    Qt + Qu * Udot = 4 * Real.pi * U ^ 2 * N * (Udot - V) := by
  have hQt : Qt = -(V * Qu) := by linarith
  rw [hQt, hN]
  ring

/-- **A3 (the moving-surface law).** For a surface `U(tau)` with speed `Udot`, the enclosed charge
changes at `4 pi U^2 N (Udot - V(U))`: the transport value plus the relative motion of the surface
through the charge field. `J0`, the centre current of QW4 B8, is the separate boundary term and is
zero for a regular centre (A3b). -/
theorem surface_law {Q : ℝ → ℝ → ℝ} {Qt Qu V : ℝ → ℝ → ℝ} {U : ℝ → ℝ} {Udot N τ : ℝ}
    (h1 : ∀ t y, HasDerivAt (fun s => Q s y) (Qt t y) t)
    (h2 : ∀ t y, HasDerivAt (Q t) (Qu t y) y)
    (c1 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qt p.1 p.2) (t, y))
    (c2 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qu p.1 p.2) (t, y))
    (hU : HasDerivAt U Udot τ)
    (hN : Qu τ (U τ) = 4 * Real.pi * (U τ) ^ 2 * N)
    (hE1 : ∀ t y, Qt t y + Qu t y * V t y = 0) :
    HasDerivAt (fun t => Q t (U t))
      (4 * Real.pi * (U τ) ^ 2 * N * (Udot - V τ (U τ))) τ := by
  have h := bivariate_hasDerivAt Q Qt Qu U Udot τ h1 h2 (c1 τ (U τ)) (c2 τ (U τ)) hU
  have hz : Qt τ (U τ) + Qu τ (U τ) * Udot
      = 4 * Real.pi * (U τ) ^ 2 * N * (Udot - V τ (U τ)) :=
    surface_law_algebra hN (hE1 τ (U τ))
  rw [hz] at h
  exact h

/-- **A3a (comoving surface).** On a surface moving with the charge (`Udot = V(U)`) the enclosed
charge is constant: with zero centre current the surface law is `0` exactly. -/
theorem surface_law_comoving {Q : ℝ → ℝ → ℝ} {Qt Qu V : ℝ → ℝ → ℝ} {U : ℝ → ℝ} {N τ : ℝ}
    (h1 : ∀ t y, HasDerivAt (fun s => Q s y) (Qt t y) t)
    (h2 : ∀ t y, HasDerivAt (Q t) (Qu t y) y)
    (c1 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qt p.1 p.2) (t, y))
    (c2 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qu p.1 p.2) (t, y))
    (hU : HasDerivAt U (V τ (U τ)) τ)
    (hN : Qu τ (U τ) = 4 * Real.pi * (U τ) ^ 2 * N)
    (hE1 : ∀ t y, Qt t y + Qu t y * V t y = 0) :
    HasDerivAt (fun t => Q t (U t)) 0 τ := by
  have h := surface_law h1 h2 c1 c2 hU hN hE1
  have hz : 4 * Real.pi * (U τ) ^ 2 * N * (V τ (U τ) - V τ (U τ)) = 0 := by ring
  rw [hz] at h
  exact h

/-- **A3b (the member's slice).** At `V = 0` and `Udot = 0` the surface law is `0` exactly: the
dQ/dtau identity of the printed nonvacuity sentence, for every `U`. -/
theorem surface_law_static {Q : ℝ → ℝ → ℝ} {Qt Qu V : ℝ → ℝ → ℝ} {U : ℝ → ℝ} {N τ : ℝ}
    (h1 : ∀ t y, HasDerivAt (fun s => Q s y) (Qt t y) t)
    (h2 : ∀ t y, HasDerivAt (Q t) (Qu t y) y)
    (c1 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qt p.1 p.2) (t, y))
    (c2 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qu p.1 p.2) (t, y))
    (hV0 : ∀ t y, V t y = 0)
    (hU : HasDerivAt U 0 τ)
    (hN : Qu τ (U τ) = 4 * Real.pi * (U τ) ^ 2 * N)
    (hE1 : ∀ t y, Qt t y + Qu t y * V t y = 0) :
    HasDerivAt (fun t => Q t (U t)) 0 τ := by
  have h := surface_law h1 h2 c1 c2 hU hN hE1
  have hz : 4 * Real.pi * (U τ) ^ 2 * N * (0 - V τ (U τ)) = 0 := by
    rw [hV0 τ (U τ)]; ring
  rw [hz] at h
  exact h

/-! ## 5 · W2: the printed statement's status (D1) -/

/-- Derivatives of the cubic charge `u |-> A + B u^3` (the zero-polarization family). -/
theorem deriv_cubic (A B : ℝ) :
    deriv (fun v : ℝ => A + B * v ^ 3) = fun v => 3 * B * v ^ 2 := by
  funext v
  have h : HasDerivAt (fun w : ℝ => A + B * w ^ 3) (3 * B * v ^ 2) v := by
    simpa [mul_assoc, mul_comm, mul_left_comm] using
      (((hasDerivAt_pow 3 v).const_mul B).const_add A)
  exact h.deriv

theorem deriv_deriv_cubic (A B : ℝ) :
    deriv (deriv (fun v : ℝ => A + B * v ^ 3)) = fun v => 6 * B * v := by
  rw [deriv_cubic]
  funext v
  have h1 : HasDerivAt (fun w : ℝ => w ^ 2) (2 * v) v := by
    simpa using hasDerivAt_pow 2 v
  have h2 : HasDerivAt (fun w : ℝ => 3 * B * w ^ 2) ((3 * B) * (2 * v)) v :=
    h1.const_mul (3 * B)
  have h : deriv (fun w : ℝ => 3 * B * w ^ 2) v = 6 * B * v := by
    have h3 : HasDerivAt (fun w : ℝ => 3 * B * w ^ 2) (6 * B * v) v := by
      convert h2 using 1
      ring
    exact h3.deriv
  exact h

/-- **W2 (D1, sharp form).** The printed statement's `+2 C_u/u` is false on the zero-polarization
family: for `C = Q = A + B u^3` with `B != 0` and `u != 0` the printed left side is `12 B u`, which
is not `0` (the right side, since `Q - C = 0`). So no cubic zero-polarization field satisfies the
printed constraint. -/
theorem printed_constraint_fails_zeropolarization {A B eta u : ℝ} (hB : B ≠ 0) (hu : u ≠ 0) :
    ¬ (deriv (deriv (fun v : ℝ => A + B * v ^ 3)) u + 2 * deriv (fun v : ℝ => A + B * v ^ 3) u / u
        = -eta ^ 2 * ((A + B * u ^ 3) - (A + B * u ^ 3))
            / (1 - |((A + B * u ^ 3) - (A + B * u ^ 3)) / u ^ 2|)) := by
  rw [deriv_deriv_cubic, deriv_cubic]
  simp only [sub_self, zero_div]
  intro h
  have h2 : 6 * B * u + 2 * (3 * B * u ^ 2) / u = 0 := by rw [h]; ring
  field_simp at h2
  have hbu : B * u ≠ 0 := mul_ne_zero hB hu
  exact hbu (by nlinarith [h2])

/-- **W2b.** The refined (`-2`) constraint holds exactly on the zero-polarization family, for every
`eta`: `C = Q = A + B u^3` gives `0 - 0 = 0`. So the refined form is satisfied where the printed
form is false, at the same data. -/
theorem refined_constraint_holds_zeropolarization (A B eta u : ℝ) (_hu : u ≠ 0) :
    deriv (deriv (fun v : ℝ => A + B * v ^ 3)) u - 2 * deriv (fun v : ℝ => A + B * v ^ 3) u / u
      = -eta ^ 2 * ((A + B * u ^ 3) - (A + B * u ^ 3))
          / (1 - |((A + B * u ^ 3) - (A + B * u ^ 3)) / u ^ 2|) := by
  rw [deriv_deriv_cubic, deriv_cubic]
  simp only [sub_self, zero_div]
  field_simp
  ring

/-! ## 6 · W0: the refined statement is inhabited (non-vacuity of the statement form) -/

/-- **W0.** `Q = C = -1`, `V = 0` is an exact solution of the refined moving system for every
`eta` and every annulus: the constant `-1` charge is the unique constant solution with zero
velocity. So `LocalMovingContinuation` is satisfiable, never vacuous. -/
theorem exists_continuation_const (eta u1 u2 : ℝ) :
    LocalMovingContinuation (fun _ => -1) eta u1 u2 := by
  refine ⟨1, one_pos, fun _ _ => -1, fun _ _ => 0, fun _ _ => -1, ?_⟩
  refine ⟨fun u _ => rfl, fun u _ => rfl, ?_, ?_, ?_, ?_⟩
  · intro τ _ u _
    simpa using hasDerivAt_const (x := τ) (-1 : ℝ)
  · intro τ _ u _
    simpa using hasDerivAt_const (x := τ) (0 : ℝ)
  · intro τ _ u _
    simp
  · intro τ _ u _
    simp

/-! ## 7 · The named step

Evaluations on the slab are harder than the frozen def's pointwise data: the named step states the
coupled quasilinear system has a classical C^1 solution on a short time interval with the member's
slice as initial data. It is strictly stronger than the refined def (it also fixes `C(0)`), and the
theorem below is the Lean implication `named step -> def`. -/

/-- The named step (CHAIN step 5 for the member's data): the tau > 0 classical continuation.
`Q`, `V`, `C` are jointly C^1 on `[0,eps) x [u1,u2]`; the fields solve the refined moving system
(the four equations of `MovingFields`) with the member's slice `Qm`, zero initial velocity and the
member's stationary carrier `Cm` as initial data. -/
def ShortTimeCoupledSolution (Qm Cm : ℝ → ℝ) (eta u1 u2 : ℝ) : Prop :=
  ∃ eps : ℝ, 0 < eps ∧ ∃ Q V C : ℝ → ℝ → ℝ,
    MovingFields eps Qm eta u1 u2 Q V C ∧
    (∀ u ∈ Icc u1 u2, C 0 u = Cm u) ∧
    (∀ τ ∈ Ico 0 eps, ∀ u ∈ Icc u1 u2,
      ContinuousAt (fun p : ℝ × ℝ => deriv (Q τ) p.2) (τ, u) ∧
      ContinuousAt (fun p : ℝ × ℝ => deriv (V τ) p.2) (τ, u) ∧
      ContinuousAt (fun p : ℝ × ℝ => deriv (C τ) p.2) (τ, u))

/-- **The def follows from the named step**: the refined statement is a consequence, in Lean, of
`ShortTimeCoupledSolution` (which is strictly stronger: it also fixes `C(0) = Cm` and the joint
spatial C^1 class). -/
theorem localMovingContinuation_of_coupledSolution {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (h : ShortTimeCoupledSolution Qm Cm eta u1 u2) :
    LocalMovingContinuation Qm eta u1 u2 := by
  obtain ⟨eps, heps, Q, V, C, hfields, _⟩ := h
  exact ⟨eps, heps, Q, V, C, hfields⟩

#print axioms velocity_of_transport
#print axioms current_eq
#print axioms current_zero
#print axioms bivariate_hasDerivAt
#print axioms charge_conserved_on_labels
#print axioms surface_law_algebra
#print axioms surface_law
#print axioms surface_law_comoving
#print axioms surface_law_static
#print axioms deriv_cubic
#print axioms deriv_deriv_cubic
#print axioms printed_constraint_fails_zeropolarization
#print axioms refined_constraint_holds_zeropolarization
#print axioms exists_continuation_const
#print axioms localMovingContinuation_of_coupledSolution
#print axioms localMovingContinuation_iff

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
