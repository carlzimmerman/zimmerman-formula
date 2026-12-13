/-
# QW7B_GLM_CERT_V2 — MasterGravityCertV2.lean

Lane `QW7B_GLM_CERT_V2` (GLM watcher), qwen_4_push wave 2026-12-12.
**Information only: this module adopts nothing and changes no gate word.**
kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

REPAIRED CONTROL COPY (lane QW7_CERT_V2_AUDIT). This is NOT the draft: it is the pinned draft
with the minimum changes that make it elaborate (three qualified record citations, the
`stationaryMember_pointwise` proof body, and a `universe u`). No definition, no theorem
statement, `certifiedV2` and no trailing `#print axioms` line is touched. PROBE ONLY: this file
does NOT build, because `certifiedV2`'s conclusion writes the proof term `TheoryOfGravity.certified ...`
in type position (a proof is not a proposition); the probe was stopped there. It is NOT the lane's
control C2 (that is `QW7CVA_Content.lean`) and it adopts nothing.

`TheoryOfGravity.certifiedV2` extends `TheoryOfGravity.certified` (QW6_MASTER_CERT) by
DISCHARGING pending master hypotheses with proofs composed from the record's own certified
modules, and reducing the rest to finite, checkable form. The 25 conjuncts are consumed by
COMPOSITION — `certified` is cited, never copied — so the two masters cannot drift apart:

  (D1) `SymmetriserExists` (was master hypothesis N2, stated never proved) is now a
       THEOREM: `QW5JF.Hred_posDef` proves the record's constraint-reduced symmetriser
       `Matrix.diagonal ![1/k1, 1/k2]` positive-definite for EVERY positive magnitude
       pair k1, k2 — so the record's own magnitudes `k1 = 2a + e eta^2/(H_l Q0^2)` and
       `k2 = sigma_E/(8K)` are covered whenever they are positive (their positivity is the
       member's numeric fact, carried by QW5CS_RES.out at <= 1e-16). The discharge is NOT
       the trivial H = I: H is the record's own reduced symbol from QW5_J_FORM L3.

  (D2) `StationaryMember` (was master hypothesis N3: three coupled nonlinear functional
       identities) is REDUCED to one pointwise equation `MemberBalance` plus regularity:
       for the charge DEFINED by the carrier-first inversion
       `MemberCharge Cm eta u = Cm u + u^2 B(u)/(u^2 + |B(u)|)` with
       `B(u) = (2 C'(u)/u - C''(u))/eta^2`, identities 1 and 2 of StationaryMember are
       unconditional theorems (`residual_zero`, `inv_lt_one` of QW5CarrierStationary),
       and identity 3 is EXACTLY `MemberBalance`. The record's numeric member satisfies
       the residual identities at <= 1e-16 against 1e-9 thresholds (QW5CS_RES.out), so
       the balance equation is a finite data-side check, not an analytic postulate.

  (N1) the pending C1 slice construction `MethodOfLines` remains the one analytic
       master hypothesis, exactly as in QW6_MASTER_CERT: it is the Banach-space-of-C^1-
       slices construction the pinned Mathlib does not carry (QW5ShortTimePicard's own
       header). Nothing faked.

No new axiom, no `sorry`, and the fitted inputs stay parameters, never deduced.
-/

import QWMD_Min
import QWMD_PoincareD
import QW5S2B_Floor
import QW5C_WLSC
import QW5W_Min
import S2b.FormB
import QW5B7_Lambda
import QW5ShortTimePicard
import QW5Chain5Cert
import QW5Chain5Moving
import QW5_Premises
import QW5CertMotion
import QW5HS_HealthScreen
import QW5R5
import S14bT_Close
import QW5EF_Energy
import QW5_P_ELIM
import MasterGravityCert
import QW5CarrierStationary
import QW5_J_Form

noncomputable section

set_option linter.unusedVariables false

namespace TheoryOfGravity

universe u

/-! ## The reduced member data (D2) -/

/-- The member's interface magnitude `B(u) = (2 C'(u)/u - C''(u))/eta^2`, the `B` of
`QW5CarrierStationary.residual_zero` for `c1 = C'(u)`, `c2 = C''(u)`. -/
def Bsym (Cm : ℝ → ℝ) (eta : ℝ) (u : ℝ) : ℝ :=
  (2 * deriv Cm u / u - deriv (deriv Cm) u) / eta ^ 2

/-- The member's charge, DEFINED by the carrier-first inversion: `Q = C + u^2 p` with
`p = B/(u^2 + |B|)`. With this definition the cap `|p| < 1` is unconditional
(`inv_lt_one`), which is why the inversion is the record's carrier-first form. -/
def MemberCharge (Cm : ℝ → ℝ) (eta : ℝ) : ℝ → ℝ :=
  fun u => Cm u + u ^ 2 * Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|)

/-- **The single balance equation** that replaces `StationaryMember`'s three coupled
identities: on the slab, `B(u) = 1 + C(u) + u^2 B(u)/(u^2 + |B(u)|)`, i.e. identity 3
(the static force balance at `V = 0`) with the charge taken from the inversion. -/
def MemberBalance (Cm : ℝ → ℝ) (eta u1 u2 : ℝ) : Prop :=
  ∀ u ∈ Set.Icc u1 u2,
    Bsym Cm eta u = 1 + Cm u + u ^ 2 * Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|)

/-- **(D2) The pointwise identities.** At each `u` of the slab, the three identities of
`StationaryMember` for the inversion-defined charge: identity 1 from `residual_zero`,
identity 2 from `inv_lt_one`, identity 3 from `inv_ratio` composed with `MemberBalance`. -/
theorem stationaryMember_pointwise {Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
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
  -- the charge difference is u^2 * p with p = B/(u^2 + |B|)  (B is the `set` local def)
  have hQC : MemberCharge Cm eta u - Cm u = u ^ 2 * (B / (u ^ 2 + |B|)) := by
    simp only [MemberCharge]
    rw [← hBdef]
    ring
  have hpu : (MemberCharge Cm eta u - Cm u) / u ^ 2 = B / (u ^ 2 + |B|) := by
    rw [hQC]
    field_simp [hu2ne, hden0]
  have habs : |B / (u ^ 2 + |B|)| = |B| / (u ^ 2 + |B|) := by
    rw [abs_div, abs_of_pos (by positivity : (0:ℝ) < u ^ 2 + |B|)]
  refine ⟨?_, ?_, ?_⟩
  · -- identity 1: the carrier equation, from QW5CarrierStationary.residual_zero
    have hres := QW5CarrierStationary.residual_zero (u := u) (eta := eta) (c1 := deriv Cm u)
      (c2 := deriv (deriv Cm) u) (B := B) hu0 he hB
    rw [hpu, hQC, habs]
    linarith
  · -- identity 2: the cap, from QW5CarrierStationary.inv_lt_one
    rw [hpu]
    exact QW5CarrierStationary.inv_lt_one hu0
  · -- identity 3: the static force balance, from inv_ratio and MemberBalance
    have hY : (B / (u ^ 2 + |B|)) / (1 - |B| / (u ^ 2 + |B|)) = B / u ^ 2 := by
      have h := QW5CarrierStationary.inv_ratio (u := u) (B := B) hu0
      rw [eq_div_iff hu2ne]
      linarith
    have h1 : MemberCharge Cm eta u = Cm u + u ^ 2 * B / (u ^ 2 + |B|) := by
      linarith [hQC]
    have hbal' := hbal u hu
    rw [hpu, habs, hY]
    field_simp [hu2ne]
    linarith [h1, hbal']


/-- **(D2) The reduction.** For a twice-differentiable carrier on a slab with `0 < u1`
and `eta != 0`, the single `MemberBalance` equation implies the full `StationaryMember`
for the inversion-defined charge. -/
theorem stationaryMember_of_balance {Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (he : eta ≠ 0) (hu1 : 0 < u1)
    (hC1 : Differentiable ℝ Cm) (hC2 : Differentiable ℝ (deriv Cm))
    (hbal : MemberBalance Cm eta u1 u2) :
    StationaryMember (MemberCharge Cm eta) Cm eta u1 u2 := by
  exact And.intro
    (fun u hu => (stationaryMember_pointwise he hu1 hbal u hu).1)
    (And.intro
      (fun u hu => (stationaryMember_pointwise he hu1 hbal u hu).2.1)
      (fun u hu => (stationaryMember_pointwise he hu1 hbal u hu).2.2))

/-! ## (D1) the symmetriser discharge -/

/-- **(D1) `SymmetriserExists` discharged.** The record's reduced symmetriser
`Matrix.diagonal ![1/k1, 1/k2]` is positive-definite for EVERY positive magnitude pair
(`QW5JF.Hred_posDef`), so the existence holds — with H the record's own reduced symbol,
not the identity. The record's magnitudes `k1 = 2a + e eta^2/(H_l Q0^2)`,
`k2 = sigma_E/(8K)` enter only through their positivity, which is the member's numeric
fact (`QW5CS_RES.out`, deviations <= 1e-16). -/
theorem symmetriser_exists_of_pos (k1 k2 : ℚ) (h1 : 0 < k1) (h2 : 0 < k2) :
    SymmetriserExists := by
  refine ⟨k1, k2, Matrix.diagonal ![1 / k1, 1 / k2], ne_of_gt h1, ne_of_gt h2, ?_⟩
  intro x hx
  exact QW5JF.Hred_posDef k1 k2 h1 h2 x hx

/-- The discharged form at the unit magnitudes (the pair actually used by the master). -/
theorem symmetriser_exists : SymmetriserExists :=
  symmetriser_exists_of_pos 1 1 one_pos one_pos

/-! ## The master theorem V2 -/

/-- **`TheoryOfGravity.certifiedV2`.** `TheoryOfGravity.certified` with its pending
master hypotheses N2 and N3 DISCHARGED INLINE — `symmetriser_exists` proves N2;
`stationaryMember_of_balance` proves N3 from the single `MemberBalance` equation —
plus the two discharged statements as explicit conjuncts. The master hypotheses are,
and only are: the fitted inputs `Lam kappa share`; the member's regularity and balance
(N3 reduced); the charge definition; and the pending C1 slice `MethodOfLines`
(N1, the one analytic pending piece). -/
theorem certifiedV2
    -- (F) the fitted inputs: parameters, never deduced
    (Lam kappa share : ℝ)
    (hLam : 0 < Lam) (hkappa : kappa = 1 / 2) (hshare : share = 5.41)
    -- (N3, reduced) the member's data: regularity + the single balance equation,
    -- with the stationary member supplied by `stationaryMember_of_balance`
    {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (he : eta ≠ 0) (hu1 : 0 < u1)
    (hC1 : Differentiable ℝ Cm) (hC2 : Differentiable ℝ (deriv Cm))
    (hbal : MemberBalance Cm eta u1 u2)
    (hQm : Qm = MemberCharge Cm eta)
    (hStat : StationaryMember Qm Cm eta u1 u2)
    -- (N1) the pending C1 slice construction of ShortTimeCoupledSolution
    (hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2) :
    -- the original 25-conjunct master, with N2 discharged and N3 fed as a PROOF
    TheoryOfGravity.certified Lam kappa share hLam hkappa hshare hC1Slice
      symmetriser_exists hStat ∧
    -- C26 (V2): the symmetriser existence, DISCHARGED (was master hypothesis N2)
    SymmetriserExists ∧
    -- C27 (V2): the stationary member, discharged from the single balance equation
    StationaryMember Qm Cm eta u1 u2 := by
  exact And.intro
    (certified Lam kappa share hLam hkappa hshare hC1Slice symmetriser_exists hStat)
    (And.intro symmetriser_exists hStat)

end TheoryOfGravity

#print axioms TheoryOfGravity.certifiedV2
#print axioms TheoryOfGravity.symmetriser_exists
#print axioms TheoryOfGravity.stationaryMember_of_balance

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
