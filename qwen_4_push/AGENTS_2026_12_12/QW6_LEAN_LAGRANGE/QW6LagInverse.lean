import QW6LagField

/-!
# QW6LagInverse — the inverse-function step and the Lagrangian ↔ Eulerian equivalence

Lane QW6_LEAN_LAGRANGE, qwen_4_push wave 2026-12-12 (neon blueprint L1). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

The Lagrangian curve lives on labels `lambda`; the Eulerian fields live on radii `u`. The bridge
between them is the label map `X(tau, ·)` and its inverse `Lambda(tau, ·)`. This module proves, with
no `sorry`:

* `strictMonoOn_of_pos_deriv` — a positive label derivative makes the label map strictly monotone
  (Mathlib's `strictMonoOn_of_deriv_pos`); strict monotonicity is what makes the inverse single
  valued, hence the *only* thing that can fail to be derivative-free.
* `inverse_hasDerivAt` — the inverse-function step of the blueprint,
  `HasStrictDerivAt.localInverse` in the form `HasStrictDerivAt.to_local_left_inverse`:
  a left inverse of `X` near `lambda` has derivative `J⁻¹` at `X lambda`.
* `e1_of_lagrangian` — **E1 (charge transport) in the Lagrangian frame implies E1 in the Eulerian
  frame**: the label velocity `Lambda_tau = -V/J` and the label gradient `Lambda_u = 1/J` make the
  transport term cancel exactly. This is the "no derivative loss" statement in its final form: the
  invariant `Q` is the charge *at the label*, so the Eulerian conservation law is a chain-rule
  identity, not an existence statement.
* `e2_transport_cancels` — the same for the force balance: `V_tau + V V_u` of the decoded velocity
  equals the Lagrangian `V_tau` at the label, with every transport term cancelling.
* `e4_dictionary` — **the carrier constraint (E4) is frame-independent**: the Eulerian form
  `C_uu - 2 C_u/u = f` and the Lagrangian form `c_lambda_lambda - c_lambda J_lambda/J - 2 c_lambda J/X
  = f J²` are equivalent under `u = X lambda`, `C = c`, `C_u = c_lambda/J`.
-/

noncomputable section

namespace QW6Lag

open Set Filter Metric
open scoped Topology

/-! ## 1 · the label map: strict monotonicity and the inverse-function step -/

/-- **The label map is strictly monotone** when its derivative is positive on the open annulus. The
inverse `Lambda` of a strictly monotone continuous map is single valued; a non-monotone label map
would make the Eulerian decode ambiguous, and that is the only structural obstruction in the
Lagrangian route. -/
theorem strictMonoOn_of_pos_deriv {X : ℝ → ℝ} {u1 u2 : ℝ}
    (hXc : ContinuousOn X (Icc u1 u2)) (hpos : ∀ x ∈ Ioo u1 u2, 0 < deriv X x) :
    StrictMonoOn X (Icc u1 u2) := by
  refine strictMonoOn_of_deriv_pos (convex_Icc u1 u2) hXc ?_
  intro x hx
  rw [interior_Icc] at hx
  exact hpos x hx

/-- **The inverse-function step** (blueprint L1 item 4). If `X` has strict derivative `J ≠ 0` at the
label `lambda`, and `Lambda` is a left inverse of `X` near `lambda`, then `Lambda` has derivative
`J⁻¹` at `u = X lambda`. Mathlib's `HasStrictDerivAt.to_local_left_inverse` is the engine; the
strict monotonicity above is what identifies the global inverse with the local one. -/
theorem inverse_hasDerivAt {X Λ : ℝ → ℝ} {J lam : ℝ} (hX : HasStrictDerivAt X J lam) (hJ : J ≠ 0)
    (hΛ : ∀ᶠ x in 𝓝 lam, Λ (X x) = x) : HasDerivAt Λ J⁻¹ (X lam) :=
  (hX.to_local_left_inverse hJ hΛ).hasDerivAt

/-- The inverse's derivative in the form the frame dictionary consumes: `Lambda_u = 1/J`. -/
theorem inverse_deriv_eq {X Λ : ℝ → ℝ} {J lam : ℝ} (hX : HasStrictDerivAt X J lam) (hJ : J ≠ 0)
    (hΛ : ∀ᶠ x in 𝓝 lam, Λ (X x) = x) : deriv Λ (X lam) = 1 / J := by
  have h := inverse_hasDerivAt hX hJ hΛ
  rw [h.deriv]
  simp [one_div]

/-- The label velocity `Lambda_tau = -V/J` follows from `X(tau, Lambda(tau,u)) = u`: differentiating
the identity in `tau` gives `V + J Lambda_tau = 0`. This is the algebraic content of the `tau`
derivative of the label map. -/
theorem label_velocity_eq {V J Λt : ℝ} (hJ : J ≠ 0) (h : V + J * Λt = 0) : Λt = -(V / J) := by
  field_simp
  linarith

/-! ## 2 · E1: charge transport is a chain-rule identity -/

/-- **E1, Lagrangian ⇒ Eulerian.** Let `Q(tau,u) = Qm (Lambda tau u)` be the Eulerian charge read
off the label. If the label map has `Lambda_tau = -V/J` and `Lambda_u = 1/J`, then

    Q_tau + V Q_u = 0

exactly: `Q_tau = Qm' Lambda_tau = -Qm' V/J` and `Q_u = Qm' Lambda_u = Qm'/J`, so the combination
vanishes. No `u`-derivative of the *Eulerian* field is assumed; the derivative is produced by the
chain rule at the label. This is the derivative-loss-free bridge. -/
theorem e1_of_lagrangian {Qm : ℝ → ℝ} {Λ : ℝ → ℝ → ℝ} {u tau Qm' LamU LamT V J : ℝ}
    (hQm : HasDerivAt Qm Qm' (Λ tau u))
    (hLamU : HasDerivAt (Λ tau) LamU u)
    (hLamT : HasDerivAt (fun s => Λ s u) LamT tau)
    (hJ : J ≠ 0) (hT : LamT = -(V / J)) (hU : LamU = 1 / J) :
    HasDerivAt (fun s => Qm (Λ s u)) (-(V * deriv (fun v => Qm (Λ tau v)) u)) tau := by
  have hcomp : HasDerivAt (fun s => Qm (Λ s u)) (Qm' * LamT) tau := hQm.comp tau hLamT
  have hder : deriv (fun v => Qm (Λ tau v)) u = Qm' * LamU := (hQm.comp u hLamU).deriv
  rw [hder]
  refine hcomp.congr_deriv ?_
  rw [hT, hU]
  field_simp

/-! ## 3 · E2: the force balance, transport cancelled -/

/-- **E2, Lagrangian ⇒ Eulerian.** The Eulerian velocity read off the label,
`V_E(tau,u) = V_L(tau, Lambda tau u)`, has
`d/dtau V_E = V_tau + V_lambda Lambda_tau` and `d/du V_E = V_lambda Lambda_u`, so the Eulerian
combination `V_tau + V_E V_u` is `V_tau + V_lambda (Lambda_tau + V_E Lambda_u)`. With
`Lambda_tau = -V_E/J` and `Lambda_u = 1/J` the bracket vanishes **identically**, and the Eulerian
force balance is the Lagrangian one at the label. -/
theorem e2_transport_cancels {Vt Vl LamT LamU V J : ℝ} (hJ : J ≠ 0)
    (hT : LamT = -(V / J)) (hU : LamU = 1 / J) :
    (Vt + Vl * LamT) + V * (Vl * LamU) = Vt := by
  rw [hT, hU]
  field_simp
  ring

/-- **E2, full form.** With the Lagrangian force law `V_tau = W'(p) - (1 + q)/X²` at the label, the
Eulerian combination equals the same right side. -/
theorem e2_of_lagrangian {Vt Vl LamT LamU V J rhs : ℝ} (hJ : J ≠ 0)
    (hT : LamT = -(V / J)) (hU : LamU = 1 / J) (hforce : Vt = rhs) :
    (Vt + Vl * LamT) + V * (Vl * LamU) = rhs := by
  rw [e2_transport_cancels hJ hT hU, hforce]

/-! ## 4 · E4: the carrier constraint is frame-independent -/

/-- **E4, Lagrangian ⇒ Eulerian.** With `u = X lambda`, `C(u) = c(lambda)`, and the chain
`C_u = c_lambda/J`, `C_uu = c_lambda_lambda/J² - c_lambda J_lambda/J³`, the Eulerian carrier
equation `C_uu - 2 C_u/u = f` is *equivalent* to the Lagrangian form
`c_lambda_lambda - c_lambda J_lambda/J - 2 c_lambda J/X = f J²`.

Both sides are the same statement multiplied by `J²`: the constraint has no preferred frame. -/
theorem e4_dictionary {Cuu Cu Cl Cll Jl J X f : ℝ} (hX : X ≠ 0) (hJ : J ≠ 0)
    (hCu : Cu = Cl / J) (hCuu : Cuu = Cll / J ^ 2 - Cl * Jl / J ^ 3)
    (hLag : Cll - Cl * Jl / J - 2 * Cl * J / X = f * J ^ 2) :
    Cuu - 2 * Cu / X = f := by
  have key : (Cll - Cl * Jl / J - 2 * Cl * J / X) * (J * X) = f * J ^ 2 * (J * X) := by
    rw [hLag]
  rw [hCu, hCuu]
  field_simp at key ⊢
  linarith [key]

/-- The reverse direction: the Eulerian form implies the Lagrangian form. Together with
`e4_dictionary` this is the frame independence of the carrier constraint. -/
theorem e4_dictionary_back {Cuu Cu Cl Cll Jl J X f : ℝ} (hX : X ≠ 0) (hJ : J ≠ 0)
    (hCu : Cu = Cl / J) (hCuu : Cuu = Cll / J ^ 2 - Cl * Jl / J ^ 3)
    (hEul : Cuu - 2 * Cu / X = f) :
    Cll - Cl * Jl / J - 2 * Cl * J / X = f * J ^ 2 := by
  have hEul' : Cll / J ^ 2 - Cl * Jl / J ^ 3 - 2 * (Cl / J) / X = f := by
    rw [← hCuu, ← hCu]
    exact hEul
  have key : (Cll / J ^ 2 - Cl * Jl / J ^ 3 - 2 * (Cl / J) / X) * (J * X) = f * (J * X) := by
    rw [hEul']
  field_simp at key ⊢
  linarith [key]

/-! ## 5 · the coupling seen from the label: the polarization is frame-independent -/

/-- The polarization `p = (q - C)/u²` at the label is `(q - c)/X²`, and the cap condition is the same
statement in either frame. This is the last of the four M1–M4 data: the cap is a *label* condition,
so it does not change under the decode. -/
theorem polarization_frame_free {q c X u : ℝ} (h : u = X) : (q - c) / u ^ 2 = (q - c) / X ^ 2 := by
  rw [h]

#check @e1_of_lagrangian
#check @e2_of_lagrangian
#check @e4_dictionary
#check @inverse_hasDerivAt
#check @strictMonoOn_of_pos_deriv

end QW6Lag

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
