/-
# QW7_CERT_V2_AUDIT — QW7CVA_Content.lean (the lane's content audit, a CONTROL)

Lane `QW7_CERT_V2_AUDIT`, qwen_4_push wave 2026-12-12.
**Information only: this module adopts nothing and changes no gate word.**
kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

The pinned draft `MasterGravityCertV2.lean` (sha256
9191407acb12674e3bde35f2dda7e8a6d1ad04eb7d120a474799841323446fef) does not compile, so its
definitions cannot be imported. This control restates the draft's three definitions **verbatim**
(`Bsym`, `MemberCharge`, `MemberBalance`; the build script diffs their text against the draft) and
proves, from the record's own modules, the content the draft claims:

  * `stationary_of_balance` — the (D2) reduction: identities 1 and 2 of `StationaryMember` are the
    record's `residual_zero` and `inv_lt_one`, and identity 3 is exactly `MemberBalance`;
  * `balance_not_true` — `MemberBalance` has content (a counterexample carrier fails it);
  * `identity3_implies_balance` — the reduction is TIGHT: identity 3 implies the balance back, so
    the draft adds no hidden strength in the forward direction (the two are equivalent);
  * `symmetriser_exists` / `symmetriser_exists_of_pos` — (D1) the draft's proof, at the draft's
    own term, with its unit instantiation made explicit.

Scope: this is the algebra of the reduction. It certifies nothing about the record's numeric
member satisfying `MemberBalance` (the lane's REPORT shows it does not), nothing about data, and
no gate word.
-/

import MasterGravityCert
import QW5CarrierStationary
import QW5_J_Form

noncomputable section

set_option linter.unusedVariables false

namespace QW7CVA

open TheoryOfGravity

/-! ## The draft's three definitions, restated verbatim -/

/-- The draft's `Bsym`, verbatim. -/
def Bsym (Cm : ℝ → ℝ) (eta : ℝ) (u : ℝ) : ℝ :=
  (2 * deriv Cm u / u - deriv (deriv Cm) u) / eta ^ 2

/-- The draft's `MemberCharge`, verbatim. -/
def MemberCharge (Cm : ℝ → ℝ) (eta : ℝ) : ℝ → ℝ :=
  fun u => Cm u + u ^ 2 * Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|)

/-- The draft's `MemberBalance`, verbatim. -/
def MemberBalance (Cm : ℝ → ℝ) (eta u1 u2 : ℝ) : Prop :=
  ∀ u ∈ Set.Icc u1 u2,
    Bsym Cm eta u = 1 + Cm u + u ^ 2 * Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|)

/-! ## (D2) the pointwise identities and the reduction -/

/-- At each `u` of the slab: identity 1 from `QW5CarrierStationary.residual_zero`, identity 2
from `QW5CarrierStationary.inv_lt_one`, identity 3 from `inv_ratio` composed with `MemberBalance`.
This is the draft's `stationaryMember_pointwise` statement, proved. -/
theorem stationary_pointwise {Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (he : eta ≠ 0) (hu1 : 0 < u1)
    (hbal : MemberBalance Cm eta u1 u2) (u : ℝ) (hu : u ∈ Set.Icc u1 u2) :
    (deriv (deriv Cm) u - 2 * deriv Cm u / u
        = -eta ^ 2 * (MemberCharge Cm eta u - Cm u)
            / (1 - |(MemberCharge Cm eta u - Cm u) / u ^ 2|)) ∧
    (|(MemberCharge Cm eta u - Cm u) / u ^ 2| < 1) ∧
    ((MemberCharge Cm eta u - Cm u) / u ^ 2 / (1 - |(MemberCharge Cm eta u - Cm u) / u ^ 2|)
        = (1 + MemberCharge Cm eta u) / u ^ 2) := by
  have hu0 : u ≠ 0 := ne_of_gt (lt_of_lt_of_le hu1 hu.1)
  have hu2ne : u ^ 2 ≠ 0 := ne_of_gt (by positivity : (0:ℝ) < u ^ 2)
  set B := Bsym Cm eta u with hBdef
  have hB : B = (2 * deriv Cm u / u - deriv (deriv Cm) u) / eta ^ 2 := rfl
  have hden0 : u ^ 2 + |B| ≠ 0 := ne_of_gt (by positivity)
  have hQC : MemberCharge Cm eta u - Cm u = u ^ 2 * B / (u ^ 2 + |B|) := by
    simp only [MemberCharge]
    rw [← hBdef]
    ring
  have hpu : (MemberCharge Cm eta u - Cm u) / u ^ 2 = B / (u ^ 2 + |B|) := by
    rw [hQC]
    field_simp [hu2ne, hden0]
  have habs : |B / (u ^ 2 + |B|)| = |B| / (u ^ 2 + |B|) := by
    rw [abs_div, abs_of_pos (by positivity : (0:ℝ) < u ^ 2 + |B|)]
  refine ⟨?_, ?_, ?_⟩
  · -- identity 1: residual_zero, in the same monomial shape as the goal
    have hres := QW5CarrierStationary.residual_zero (u := u) (eta := eta) (c1 := deriv Cm u)
      (c2 := deriv (deriv Cm) u) (B := B) hu0 he hB
    have hkey : eta ^ 2 * (u ^ 2 * (B / (u ^ 2 + |B|))) / (1 - |B| / (u ^ 2 + |B|))
        = eta ^ 2 * (u ^ 2 * B / (u ^ 2 + |B|)) / (1 - |B| / (u ^ 2 + |B|)) := by ring
    rw [hkey] at hres
    rw [hpu, hQC, habs]
    rw [show -eta ^ 2 * (u ^ 2 * B / (u ^ 2 + |B|)) / (1 - |B| / (u ^ 2 + |B|))
        = -(eta ^ 2 * (u ^ 2 * B / (u ^ 2 + |B|)) / (1 - |B| / (u ^ 2 + |B|))) from by ring]
    linarith
  · -- identity 2: the cap
    rw [hpu]
    exact QW5CarrierStationary.inv_lt_one hu0
  · -- identity 3: the static force balance
    have hY : (B / (u ^ 2 + |B|)) / (1 - |B| / (u ^ 2 + |B|)) = B / u ^ 2 := by
      rw [QW5CarrierStationary.inv_den hu0]
      field_simp [hden0, hu2ne]
    have h1 : MemberCharge Cm eta u = Cm u + u ^ 2 * B / (u ^ 2 + |B|) := by
      linarith [hQC]
    have hbal' := hbal u hu
    rw [hpu, habs, hY]
    field_simp [hu2ne]
    linarith [h1, hbal']

/-- **(D2) the reduction.** `MemberBalance` implies the full `StationaryMember` for the
inversion-defined charge. -/
theorem stationary_of_balance {Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (he : eta ≠ 0) (hu1 : 0 < u1)
    (hC1 : Differentiable ℝ Cm) (hC2 : Differentiable ℝ (deriv Cm))
    (hbal : MemberBalance Cm eta u1 u2) :
    StationaryMember (MemberCharge Cm eta) Cm eta u1 u2 := by
  exact And.intro
    (fun u hu => (stationary_pointwise he hu1 hbal u hu).1)
    (And.intro
      (fun u hu => (stationary_pointwise he hu1 hbal u hu).2.1)
      (fun u hu => (stationary_pointwise he hu1 hbal u hu).2.2))

/-- **The reduction is TIGHT**: identity 3 of `StationaryMember` implies `MemberBalance` back.
So the draft's forward step adds no strength the record's identity 3 did not already carry. -/
theorem identity3_implies_balance {Cm : ℝ → ℝ} {eta u : ℝ}
    (hu : 0 < u) (he : eta ≠ 0)
    (h : (MemberCharge Cm eta u - Cm u) / u ^ 2
          / (1 - |(MemberCharge Cm eta u - Cm u) / u ^ 2|) = (1 + MemberCharge Cm eta u) / u ^ 2) :
    Bsym Cm eta u = 1 + Cm u + u ^ 2 * Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|) := by
  have hu0 : u ≠ 0 := ne_of_gt hu
  have hu2ne : u ^ 2 ≠ 0 := ne_of_gt (by positivity : (0:ℝ) < u ^ 2)
  set B := Bsym Cm eta u with hBdef
  have hden0 : u ^ 2 + |B| ≠ 0 := ne_of_gt (by positivity)
  have hQC : MemberCharge Cm eta u - Cm u = u ^ 2 * B / (u ^ 2 + |B|) := by
    simp only [MemberCharge]
    rw [← hBdef]
    ring
  have hpu : (MemberCharge Cm eta u - Cm u) / u ^ 2 = B / (u ^ 2 + |B|) := by
    rw [hQC]
    field_simp [hu2ne, hden0]
  have habs : |B / (u ^ 2 + |B|)| = |B| / (u ^ 2 + |B|) := by
    rw [abs_div, abs_of_pos (by positivity : (0:ℝ) < u ^ 2 + |B|)]
  have hY : (B / (u ^ 2 + |B|)) / (1 - |B| / (u ^ 2 + |B|)) = B / u ^ 2 := by
    rw [QW5CarrierStationary.inv_den hu0]
    field_simp [hden0, hu2ne]
  rw [hpu, habs, hY] at h
  have hB : B = 1 + MemberCharge Cm eta u := by
    field_simp [hu2ne] at h
    linarith
  have hQeq : MemberCharge Cm eta u = Cm u + u ^ 2 * B / (u ^ 2 + |B|) := by
    linarith [hQC]
  rw [hQeq] at hB
  linarith

/-- **`MemberBalance` is not `True`.** For the zero carrier on `[0,1]` the balance reads
`0 = 1`, so the equation has content. -/
theorem balance_not_true : ¬ MemberBalance (fun _ : ℝ => 0) 1 0 1 := by
  intro h
  have h1 := h 1 (by norm_num [Set.mem_Icc])
  simp [Bsym] at h1

/-! ## (D1) the symmetriser discharge: the draft's own term -/

/-- The draft's `symmetriser_exists_of_pos`, verbatim in statement and proof. -/
theorem symmetriser_exists_of_pos (k1 k2 : ℚ) (h1 : 0 < k1) (h2 : 0 < k2) :
    SymmetriserExists := by
  refine ⟨k1, k2, Matrix.diagonal ![1 / k1, 1 / k2], ne_of_gt h1, ne_of_gt h2, ?_⟩
  intro x hx
  exact QW5JF.Hred_posDef k1 k2 h1 h2 x hx

/-- The draft's `symmetriser_exists`, verbatim: the unit instantiation. -/
theorem symmetriser_exists : SymmetriserExists :=
  symmetriser_exists_of_pos 1 1 one_pos one_pos

/-- **(D1) as it actually is.** The closed term used by the draft IS the unit-magnitude
instantiation: its witnesses are `k1 = k2 = 1` and `H = diag(1,1) = 1`, not the record's
magnitudes and not a record symbol. -/
theorem symmetriser_exists_is_unit :
    symmetriser_exists = symmetriser_exists_of_pos 1 1 one_pos one_pos := rfl

end QW7CVA

#print axioms QW7CVA.stationary_pointwise
#print axioms QW7CVA.stationary_of_balance
#print axioms QW7CVA.identity3_implies_balance
#print axioms QW7CVA.balance_not_true
#print axioms QW7CVA.symmetriser_exists_of_pos
#print axioms QW7CVA.symmetriser_exists
#print axioms QW7CVA.symmetriser_exists_is_unit

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
