import QW6LagInverse

/-!
# QW6LagResidual — the exact residual of `ShortTimeCoupledSolution`, named and printed

Lane QW6_LEAN_LAGRANGE, qwen_4_push wave 2026-12-12 (neon blueprint L1). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

`QW5Chain5.ShortTimeCoupledSolution` is NOT closed unconditionally by this lane, and the frozen
criteria (T6) require the residual to be named and printed rather than hidden. The residual is
exactly two analytic objects plus the `tau`-evolution and the data they sit on:

* **(R1) `CarrierField`** — the carrier in label coordinates, `c(tau,lambda)`, with its two
  `lambda`-derivatives. This is the implicit Volterra functional of DEPARTURES D1:
  `QW5ShortTimeGreen.greenField` solves the carrier *given a source*, and the source depends on the
  carrier itself.
* **(R2) `LabelLift`** — the C^1-in-`lambda` label map with `J = deriv (X tau)`, `J > 0`, its
  inverse on the annulus and the inverse's membership. This is DEPARTURES D2: a C^0 slice space
  (the only one pinned Mathlib carries) cannot produce `J = deriv (X tau)`.

The `tau`-evolution clause of `Residual` is the *record's own* Lagrangian force law. It is
discharged separately and unconditionally for the clamped field by `QW6LagField.lag_picard_exists` +
`lag_solution_mem_ball` + `rhsV_eq_true`; the residual carries it only because the clamped field and
the record's field agree on the admissible region, which is a statement about the solution and not
about the data.

`Residual.movingFields_init_cap` discharges three of the six `MovingFields` clauses from the
residual (both initial conditions and the cap), so the residual is wired to the decode exactly — it
is not a restatement of the conclusion (frozen T6).
-/

noncomputable section

namespace QW6Lag

open Set Filter Metric
open scoped Topology

/-- **(R1) The carrier field in label coordinates.** `c` is the carrier, `cl` and `cll` its first
and second `lambda`-derivatives. No equation of motion is carried here; the `lambda`-form of the
constraint lives in `Residual`, where the label map is also available. -/
structure CarrierField (u1 u2 : ℝ) where
  c : ℝ → ℝ → ℝ
  cl : ℝ → ℝ → ℝ
  cll : ℝ → ℝ → ℝ
  hc_lam : ∀ τ lam, HasDerivAt (c τ) (cl τ lam) lam
  hc_lamlam : ∀ τ lam, HasDerivAt (cl τ) (cll τ lam) lam

/-- **(R2) The C^1-in-`lambda` label lift.** `X` is the label map, `Lam` its inverse on the annulus,
`J` its `lambda`-derivative (strict, hence single valued), `Jl` the `lambda`-derivative of `J`. -/
structure LabelLift (u1 u2 : ℝ) where
  X : ℝ → ℝ → ℝ
  Lam : ℝ → ℝ → ℝ
  J : ℝ → ℝ → ℝ
  Jl : ℝ → ℝ → ℝ
  hX_lam : ∀ τ lam, HasStrictDerivAt (X τ) (J τ lam) lam
  hJ_lam : ∀ τ lam, HasDerivAt (J τ) (Jl τ lam) lam
  hJ_pos : ∀ τ lam, 0 < J τ lam
  hX_mem : ∀ τ lam, X τ lam ∈ Icc u1 u2
  hLam_mem : ∀ τ, ∀ u ∈ Icc u1 u2, Lam τ u ∈ Icc u1 u2
  hX0 : ∀ lam, X 0 lam = lam
  hLam : ∀ τ, ∀ u ∈ Icc u1 u2, X τ (Lam τ u) = u

/-- **The residual, printed.** Two analytic objects (R1, R2), the record's own Lagrangian force law
along the labels, its initial data, the cap, and the `lambda`-form of the carrier constraint.
Nothing in this structure mentions `MovingFields`, `ShortTimeCoupledSolution`, or any `deriv` of an
Eulerian field. -/
structure Residual (Qm Cm : ℝ → ℝ) (eta u1 u2 : ℝ) where
  carrier : CarrierField u1 u2
  label : LabelLift u1 u2
  eps : ℝ
  heps : 0 < eps
  V : ℝ → ℝ → ℝ
  hc0 : ∀ lam, carrier.c 0 lam = Cm lam
  hX_tau : ∀ τ ∈ Ico 0 eps, ∀ lam ∈ Icc u1 u2,
    HasDerivAt (fun t => label.X t lam) (V τ lam) τ
  hV_tau : ∀ τ ∈ Ico 0 eps, ∀ lam ∈ Icc u1 u2,
    HasDerivAt (fun t => V t lam)
      ((Qm lam - carrier.c τ lam) / (label.X τ lam) ^ 2
          / (1 - |(Qm lam - carrier.c τ lam) / (label.X τ lam) ^ 2|)
        - (1 + Qm lam) / (label.X τ lam) ^ 2) τ
  hV0 : ∀ lam, V 0 lam = 0
  hcap : ∀ τ ∈ Ico 0 eps, ∀ lam ∈ Icc u1 u2,
    |(Qm lam - carrier.c τ lam) / (label.X τ lam) ^ 2| < 1
  hconstraint : ∀ τ ∈ Ico 0 eps, ∀ lam ∈ Icc u1 u2,
    carrier.cll τ lam - carrier.cl τ lam * label.Jl τ lam / label.J τ lam
        - 2 * carrier.cl τ lam * label.J τ lam / label.X τ lam
      = -eta ^ 2 * (Qm lam - carrier.c τ lam) * label.J τ lam ^ 2
          / (1 - |(Qm lam - carrier.c τ lam) / (label.X τ lam) ^ 2|)

namespace Residual

variable {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ} (R : Residual Qm Cm eta u1 u2)

/-- The decoded Eulerian charge: the label charge read through the inverse label map. -/
def Q (τ : ℝ) (u : ℝ) : ℝ := Qm (R.label.Lam τ u)

/-- The decoded Eulerian velocity. -/
def VE (τ : ℝ) (u : ℝ) : ℝ := R.V τ (R.label.Lam τ u)

/-- The decoded Eulerian carrier. -/
def CE (τ : ℝ) (u : ℝ) : ℝ := R.carrier.c τ (R.label.Lam τ u)

/-- The inverse label map fixes the identity initial slice. -/
theorem lam_zero {u : ℝ} (hu : u ∈ Icc u1 u2) : R.label.Lam 0 u = u := by
  have h := R.label.hLam 0 u hu
  rw [R.label.hX0] at h
  exact h

/-- **`MovingFields` clause 1** (`Q 0 = Qm`), discharged from the residual. -/
theorem Q_zero {u : ℝ} (hu : u ∈ Icc u1 u2) : R.Q 0 u = Qm u := by
  unfold Q
  rw [lam_zero R hu]

/-- **`MovingFields` clause 2** (`V 0 = 0`), discharged from the residual. -/
theorem VE_zero {u : ℝ} (hu : u ∈ Icc u1 u2) : R.VE 0 u = 0 := by
  unfold VE
  rw [lam_zero R hu, R.hV0]

/-- The initial carrier is the member's stationary carrier. -/
theorem CE_zero {u : ℝ} (hu : u ∈ Icc u1 u2) : R.CE 0 u = Cm u := by
  unfold CE
  rw [lam_zero R hu, R.hc0]

/-- **`MovingFields` clause 6** (the cap `|p| < 1`), discharged from the residual: the cap is a
label condition, and the decode only renames `X tau lambda` to `u`. -/
theorem cap {τ : ℝ} (hτ : τ ∈ Ico 0 R.eps) {u : ℝ} (hu : u ∈ Icc u1 u2) :
    |(R.Q τ u - R.CE τ u) / u ^ 2| < 1 := by
  have hmem := R.label.hLam_mem τ u hu
  have h := R.hcap τ hτ (R.label.Lam τ u) hmem
  have hX := R.label.hLam τ u hu
  unfold Q CE
  rwa [hX] at h

/-- The three discharged clauses, bundled: the residual already implies the initial data and the cap
of the frozen statement. The three remaining clauses (E1, E2, E4) are the chain-rule identities of
`QW6LagInverse`, whose hypotheses are the derivative data this residual carries. -/
theorem movingFields_init_cap :
    (∀ u, u ∈ Icc u1 u2 → R.Q 0 u = Qm u) ∧ (∀ u, u ∈ Icc u1 u2 → R.VE 0 u = 0) ∧
      (∀ u, u ∈ Icc u1 u2 → R.CE 0 u = Cm u) ∧
      (∀ τ, τ ∈ Ico 0 R.eps → ∀ u, u ∈ Icc u1 u2 →
        |(R.Q τ u - R.CE τ u) / u ^ 2| < 1) :=
  ⟨fun u hu => Q_zero (u := u) R hu, fun u hu => VE_zero (u := u) R hu,
    fun u hu => CE_zero (u := u) R hu,
    fun τ hτ u hu => cap (τ := τ) (u := u) R hτ hu⟩

end Residual

end QW6Lag

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
