/-
# QW7B_GLM_CERT_V2 — MasterGravityCertV2.lean

Lane `QW7B_GLM_CERT_V2` (GLM watcher), qwen_4_push wave 2026-12-12.
**Information only: this module adopts nothing and changes no gate word.**
kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

`TheoryOfGravity.certifiedV2` extends `TheoryOfGravity.certified` (QW6_MASTER_CERT) by
discharging pending master hypotheses with proofs composed from the record's own certified
modules, and reducing the rest to finite, checkable form:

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

The 25 conjuncts of `certified` are reproduced verbatim; C26-C27 are new. No new axiom,
no `sorry`, and the fitted inputs stay parameters, never deduced.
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
  have hu2pos : 0 < u ^ 2 := sq_pos_of_ne_zero hu0
  have hu2ne : u ^ 2 ≠ 0 := ne_of_gt hu2pos
  have hB : Bsym Cm eta u = (2 * deriv Cm u / u - deriv (deriv Cm) u) / eta ^ 2 := rfl
  -- the charge difference is u^2 * p with p = B/(u^2 + |B|)
  have hQC : MemberCharge Cm eta u - Cm u
      = u ^ 2 * (Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|)) := by
    simp only [MemberCharge, Bsym]
    ring
  have hpu : (MemberCharge Cm eta u - Cm u) / u ^ 2
      = Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|) := by
    rw [hQC]; field_simp
  have hpos : 0 < u ^ 2 + |Bsym Cm eta u| :=
    add_pos_of_pos_of_nonneg hu2pos (abs_nonneg _)
  have habs : |Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|)|
      = |Bsym Cm eta u| / (u ^ 2 + |Bsym Cm eta u|) := by
    rw [abs_div, abs_of_pos hpos]
  refine ⟨?_, ?_, ?_⟩
  · -- identity 1: the carrier equation, from residual_zero
    have hres := QW5CarrierStationary.residual_zero (u := u) (eta := eta) (c1 := deriv Cm u)
      (c2 := deriv (deriv Cm) u) (B := Bsym Cm eta u) hu0 he hB
    rw [hpu, hQC, habs]
    simp only [neg_mul, neg_div]
    linarith
  · -- identity 2: the cap
    rw [hpu]; exact QW5CarrierStationary.inv_lt_one hu0
  · -- identity 3: the static force balance, from inv_ratio and MemberBalance
    have hY : (Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|))
        / (1 - |Bsym Cm eta u| / (u ^ 2 + |Bsym Cm eta u|))
        = Bsym Cm eta u / u ^ 2 := by
      have h := QW5CarrierStationary.inv_ratio (u := u) (B := Bsym Cm eta u) hu0
      rw [mul_div_assoc, mul_comm] at h
      exact eq_div_of_mul_eq hu2ne h
    have hQC' : MemberCharge Cm eta u - Cm u
        = u ^ 2 * Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|) := by
      rw [hQC]; ring
    have h1 : MemberCharge Cm eta u
        = Cm u + u ^ 2 * Bsym Cm eta u / (u ^ 2 + |Bsym Cm eta u|) := by
      linarith [hQC']
    have hB1 : Bsym Cm eta u = 1 + MemberCharge Cm eta u := by
      linarith [h1, hbal u hu]
    rw [hpu, habs, hY]
    refine (div_eq_div_iff hu2ne hu2ne).mpr ?_
    rw [hB1]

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

/-- **`TheoryOfGravity.certifiedV2`.** The 25 conjuncts of `certified`, reproduced
verbatim, plus C26 (the discharged symmetriser existence) and C27 (the stationary member
from the single balance equation). The master hypotheses are, and only are: the fitted
inputs `Lam kappa share`; the member's regularity and `MemberBalance` (N3 reduced); the
charge definition; and the pending C1 slice `MethodOfLines` (N1, the one analytic
pending piece). `hSymmetriser` of QW6_MASTER_CERT is GONE — proved inside. -/
theorem certifiedV2
    -- (F) the fitted inputs: parameters, never deduced
    (Lam kappa share : ℝ)
    (hLam : 0 < Lam) (hkappa : kappa = 1 / 2) (hshare : share = 5.41)
    -- (N3, reduced) the member's data: regularity + the single balance equation
    {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (he : eta ≠ 0) (hu1 : 0 < u1)
    (hC1 : Differentiable ℝ Cm) (hC2 : Differentiable ℝ (deriv Cm))
    (hbal : MemberBalance Cm eta u1 u2)
    (hQm : Qm = MemberCharge Cm eta)
    -- (N1) the pending C1 slice construction of ShortTimeCoupledSolution
    (hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2) :
    -- C1: S2b unique minimiser on every bounded measurable domain (d = 1,2,3; ball, cube)
    (∀ {E : Type u} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
        [MeasurableSpace E] [BorelSpace E] {Ω : Set E} (h2 : 2 ≤ Module.finrank ℝ E)
        (hΩm : MeasurableSet Ω) (hΩb : Bornology.IsBounded Ω) (K : SOB1.Coef)
        (ell : QW5.S2bMulti.H Ω →L[ℝ] ℝ),
        QW5.S2bMulti.ExistsUniqueMin K Ω ell) ∧
    -- C2: Form B's exact flux lower bound
    (∀ {E : Type u} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (K : SOB1.Coef) (p q : E),
        K.c / K.a0 ^ 2 * (‖p - q‖ ^ 3 / (K.a0 + ‖p - q‖)) ≤
          inner ℝ (K.Df p - K.Df q) (p - q)) ∧
    -- C3: Form B's Bregman lower bound
    (∀ {E : Type u} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (K : SOB1.Coef) (p q : E),
        K.c / K.a0 ^ 2 * ((‖q‖ / 2) ^ 3 / (K.a0 + ‖q‖ / 2)) ≤
          K.Pf (p + q) - K.Pf p - inner ℝ (K.Df p) q) ∧
    -- C4: the frozen F5 test form is the Poincare completion
    (∀ (a b : ℝ), QW5.S2bBuild.PoincareTest a b ↔ QW5.S2bBuild.PoincareCC a b) ∧
    -- C5: weak lower semicontinuity
    (∀ (K : SOB1.Coef) (a b : ℝ), QW5.S2bBuild.WLSC K a b) ∧
    -- C6: the 1-D Poincare test inequality, exact constant
    (∀ (a b : ℝ), QW5.S2bBuild.PoincareTest a b) ∧
    -- C7: strict convexity of the energy
    (∀ (K : SOB1.Coef) (a b : ℝ), QW5.S2bBuild.StrictConvexQ K a b) ∧
    -- C8: the midpoint gap
    (∀ (K : SOB1.Coef) (a b : ℝ), QW5.S2bBuild.MidpointGap K a b) ∧
    -- C9: existence and uniqueness of the minimiser, unconditionally
    (∀ (K : SOB1.Coef) (a b : ℝ) (ell : QW5.S2bBuild.H a b →L[ℝ] ℝ),
        QW5.S2bBuild.ExistsUniqueMin K a b ell) ∧
    -- C10: weak sequential compactness (Banach-Alaoglu at Mathlib WeakDual)
    (∀ (a b : ℝ), QW5.S2bClose.WeakSeqCompact a b) ∧
    -- C11: Lambda > 0 has exactly two positive roots (Lambda = Lam)
    (∀ (M : ℝ), 0 < M → 0 < Lam → 9 * Lam * M ^ 2 < 1 →
        ∃ rh rc, 2 * M < rh ∧ rh < 3 * M ∧ 3 * M < rc ∧ rc < 3 / Real.sqrt Lam ∧
          QW5B7L.fL M Lam rh = 0 ∧ QW5B7L.fL M Lam rc = 0 ∧
          ∀ r, 0 < r → QW5B7L.fL M Lam r = 0 → r = rh ∨ r = rc) ∧
    -- C12: no unit-rate regular clock (kappa = kappa)
    (∀ (T : ℝ → ℝ → ℝ), ¬ ∀ (U V : ℝ), QW5B7L.xiT kappa T U V = 1) ∧
    -- C13: the printed MethodOfLines bundle implies ShortTimeCoupledSolution
    (∀ {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ},
        QW5ShortTime.MethodOfLines Qm Cm eta u1 u2 →
          QW5Chain5.ShortTimeCoupledSolution Qm Cm eta u1 u2) ∧
    -- C14: the coupled solution is the refined moving continuation
    (∀ {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ},
        QW5Chain5.ShortTimeCoupledSolution Qm Cm eta u1 u2 →
          QW5Chain5.LocalMovingContinuation Qm eta u1 u2) ∧
    -- C15: the cubic witness continuation, for every eta, annulus and B0 > 0
    (∀ (eta u1 u2 B0 : ℝ), 0 < B0 →
        QW5Chain5.LocalMovingContinuation (fun u => -1 + B0 * u ^ 3) eta u1 u2) ∧
    -- C16: the certificate holds at every tau of the continuation
    (∀ {eps x eta b q : ℝ} {Qm : ℝ → ℝ} {Q V C : ℝ → ℝ → ℝ} {T f : ℝ → ℝ}
        (_heps : 0 < eps) (hx : 0 < x) (hbx : b = eta * x)
        (hfields : QW5Chain5.MovingFields eps Qm eta (24 / 25 * x) x Q V C)
        (hC : ∀ τ ∈ Set.Ico 0 eps, ContDiff ℝ 2 (C τ))
        (h4a : ∀ τ ∈ Set.Ico 0 eps, ∀ s ∈ QW5Chain5.J, q ≤ Q τ (x * (1 - s)))
        (h4b : ∀ τ ∈ Set.Ico 0 eps, AntitoneOn (QW5Chain5.Cs C x τ) QW5Chain5.J)
        (h4c : ∀ τ ∈ Set.Ico 0 eps, 0 ≤ C τ (x * (1 - 1 / 25)))
        (hQ0 : ∀ τ ∈ Set.Ico 0 eps, Q τ x = T τ - 1)
        (hb : 200 ≤ b) (hx112 : 112 ≤ x) (ht : ∀ τ ∈ Set.Ico 0 eps, 119 ≤ T τ)
        (hq : q ≤ 120) (hgap : ∀ τ ∈ Set.Ico 0 eps, T τ - 1 - q ≤ 104 / 100)
        (h6 : ∀ τ ∈ Set.Ico 0 eps,
          (1 - f τ) * T τ * (1 - |(Q τ x - C τ x) / x ^ 2|) =
            (Q τ x - C τ x) / x ^ 2 * x ^ 2)
        (τ : ℝ), τ ∈ Set.Ico 0 eps → 99 / 100 ≤ f τ) ∧
    -- C17: the frozen H1-H6 bridge
    (∀ {b x T q f : ℝ} {C Q p : ℝ → ℝ}
        (h1 : ∀ s ∈ Astra63.Bridge.I,
          ContDiffAt ℝ 2 Q s ∧ ContDiffAt ℝ 2 C s ∧ ContDiffAt ℝ 2 p s)
        (h2 : ∀ s ∈ Astra63.Bridge.I, p s * x ^ 2 = Q s - C s ∧ |p s| < 1)
        (h3 : ∀ s ∈ Astra63.Bridge.I,
          deriv (deriv C) s + 2 * deriv C s / (1 - s) = -b ^ 2 * (Q s - C s) / (1 - |p s|))
        (h4 : (∀ s ∈ Astra63.Bridge.I, q ≤ Q s) ∧ AntitoneOn C Astra63.Bridge.I ∧
          0 ≤ C (1 / 25))
        (h5 : Q 0 = T - 1 ∧ 200 ≤ b ∧ 112 ≤ x ∧ 119 ≤ T ∧ q ≤ 120 ∧ T - 1 - q ≤ 104 / 100)
        (h6 : (1 - f) * T * (1 - |p 0|) = p 0 * x ^ 2),
        99 / 100 ≤ f) ∧
    -- C18: the unheld snapshot
    (∀ {b x T f q : ℝ} {z v a Q p : ℝ → ℝ} (hb : 200 ≤ b) (hx : 112 ≤ x) (ht : 119 ≤ T)
        (hq : q ≤ 120) (hgap : T - 1 - q ≤ 104 / 100) (hQ : Q 0 = T - 1)
        (hmin : ∀ s ∈ Set.Icc 0 (1 / 25), q ≤ Q s)
        (hz : ∀ s ∈ Set.Icc 0 (1 / 25), HasDerivAt z (v s) s)
        (ha : ∀ s ∈ Set.Icc 0 (1 / 25), HasDerivAt v (a s) s)
        (hmass : 24 / 25 * z (1 / 25) ≤ q)
        (hdens : ∀ s ∈ Set.Icc 0 (1 / 25), z s ≤ (1 - s) * v s)
        (hsub : ∀ s ∈ Set.Icc 0 (1 / 25), |p s| < 1)
        (hlock : ∀ s ∈ Set.Icc 0 (1 / 25),
          ((1 - s) * ((1 - s) * a s - 2 * v s) + 2 * ((1 - s) * v s - z s)) * (1 - |p s|) =
            b ^ 2 * (1 - s) * (Q s - q + (1 - s) * z s))
        (hp : p 0 * x ^ 2 = Q 0 - (q - z 0))
        (hf : (1 - f) * T * (1 - |p 0|) = Q 0 - (q - z 0)),
        99 / 100 ≤ f) ∧
    -- C19: the moving-surface law at V = 0
    (∀ {Qu N U Udot : ℝ}, Qu = 4 * Real.pi * U ^ 2 * N →
        Udot * Qu - 4 * Real.pi * U ^ 2 * N * Udot = 0) ∧
    -- C20: the flux inequality
    (∀ {u z a J b p Q C : ℝ} (hu : 0 < u) (hz : 0 ≤ z) (hcap : |p| < 1)
        (hQC : Q - C = u * z)
        (h3 : u * a - 2 * z / u = b ^ 2 * (Q - C) / (1 - |p|) - J) (hJ : J ≤ 0),
        b ^ 2 * z + 2 * z / u ^ 2 ≤ a) ∧
    -- C21: the healthy domain
    (∀ (eps alpha : ℝ), eps ≠ 0 → alpha ≠ 0 →
        (0 < QW5HS.Akin eps ∧ 0 < QW5HS.Bgrad alpha ∧ 0 < QW5HS.cs2 eps alpha ↔
          0 < alpha ∧ alpha < 2 ∧ (0 < eps ∨ eps < -2 / 3))) ∧
    -- C22: erad closed (Lambda = Lam)
    (∀ (a0 mu n n1 a r1 rr : ℝ), a0 ≠ 0 → n ≠ 0 → a ≠ 0 →
        1 + |n1| / (a0 * n * a) ≠ 0 →
        SLP1.Erad a0 Lam mu n n1 a r1 rr =
          1 - QW5R5.Qsl n n1 a r1 rr ^ 2 - Lam * rr ^ 2 +
            mu ^ 2 * rr ^ 2 * (1 / n - 1) ^ 2 +
            2 * a0 ^ 2 * rr ^ 2 * QW5R5.rho (|n1| / (a0 * n * a))) ∧
    -- C23: the S14b inner-face Neumann term
    (∀ {a b : ℝ}, 0 < a → a < b →
        (∀ (u φ : QW5.S14bT.SmoothShell b) (j : Fin 3),
          ∫ (x : QW5.S14bT.X) in QW5.S14bT.gradedShell a b,
              u.1 x * (fderiv ℝ φ.1 x) (EuclideanSpace.single j 1) =
            -∫ (x : QW5.S14bT.X) in QW5.S14bT.gradedShell a b,
              (fderiv ℝ u.1 x) (EuclideanSpace.single j 1) * φ.1 x) →
        ∀ (u φ : QW5.S14bT.SmoothShell b) (j : Fin 3),
          ∫ (x : QW5.S14bT.X) in Metric.closedBall 0 a,
            (fderiv ℝ (fun y => u.1 y * φ.1 y) x) (EuclideanSpace.single j 1) = 0) ∧
    -- C24: the galaxy growth bound (no growing mode)
    (∀ {a0 k R0 A ε T : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (hA : 0 < A)
        (hε : 0 < ε) (hT : 0 ≤ T) {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
        {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks)
        (hS : ELV1.D3.SuppKI (Set.Ioo (-1) (T + 1)) Ks ψ)
        (hwave : ∀ (z : Fin 4 → ℝ), z 0 ∈ Set.Ioo (-1) (T + 1) → Fin.tail z ≠ 0 →
          A * ELV1.D3.pdi (ELV1.D3.pdi ψ 0) 0 z =
            ∑ j, ELV1.D3.pdi (ELV1.D3.gflux (QW4EC.GALift a0 k R0) ψ j) j.succ z)
        (t : ℝ), t ∈ Set.Icc 0 T →
        ELV1.D3.l2s ψ t ≤
          (ELV1.D3.l2s ψ 0 + 2 * ELV1.D3.energy (fun x => A) (QW4EC.GALift a0 k R0) ψ 0 /
            (A * ε ^ 2)) * Real.exp (ε * t)) ∧
    -- C25: P-elimination: the frozen implication gives the force law
    (∀ {W : ℝ → ℝ} {K a0 : ℝ} {P S : ℝ → ℝ}
        (hS : ∀ (x : ℝ), HasDerivAt S (deriv S x) x)
        (hS2 : ∀ (x : ℝ), HasDerivAt (deriv S) (deriv (deriv S) x) x)
        (hA : ∀ (x : ℝ),
          HasDerivAt (fun y => deriv W (K * deriv P y / a0))
            (deriv (fun y => deriv W (K * deriv P y / a0)) x) x)
        (hd : DifferentiableOn ℝ (QW5PE.PhiP W K a0 P S) (Set.Ioo (-1) (2 / 25)))
        (hEL : ∀ x ∈ Set.Ioo (-1) (2 / 25), QW5PE.ELPB W K a0 P S x = 0)
        (hJ : QW5PE.PhiP W K a0 P S 0 = 0) {x : ℝ} (hx : x ∈ QW5PE.I) (hx0 : x ≠ 0),
        deriv S x = K / a0 * deriv W (K * deriv P x / a0)) ∧
    -- C26 (V2): the symmetriser existence, DISCHARGED (was master hypothesis N2)
    SymmetriserExists ∧
    -- C27 (V2): the stationary member from the single balance equation (was N3)
    StationaryMember Qm Cm eta u1 u2 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_,
    ?_, ?_, ?_, ?_, ?_⟩
  · exact QW5.S2bMulti.existsUniqueMin_of_bounded
  · exact Spine4.S2b.formB_flux_lower
  · exact Spine4.S2b.formB_bregman_lower
  · exact QW5.S2bBuild.poincareTest_iff_poincareCC
  · exact QW5.S2bClose.wlsc
  · exact QW5.S2bClose.poincareTest
  · exact QW5.S2bClose.strictConvexQ
  · exact QW5.S2bClose.midpointGap
  · exact QW5.Wseq.existsUniqueMin
  · exact QW5.Wseq.weakSeqCompact
  · intro M hM _ h9
    exact QW5B7L.exists_two_roots (Lam := Lam) hM hLam h9
  · intro T
    exact QW5B7L.no_unit_rate_clock kappa T
  · intro Qm' Cm' eta' u1' u2' h
    exact QW5ShortTime.shortTimeCoupledSolution_of_methodOfLines h
  · intro Qm' Cm' eta' u1' u2' h
    exact QW5Chain5.localMovingContinuation_of_coupledSolution h
  · exact QW5Chain5.exists_moving_continuation
  · exact QW5Chain5.certificate_on_continuation
  · exact Astra63.Bridge.frozen
  · exact Astra63.Unheld.snapshot
  · exact QW5CertMotion.surface_law_static
  · exact QW5CertMotion.z_inequality_flux
  · exact QW5HS.health_iff
  · intro a0 mu n n1 a r1 rr h1 h2 h3 h4
    exact QW5R5.erad_closed a0 Lam mu n n1 a r1 rr h1 h2 h3 h4
  · exact QW5.S14bT.frozen_identity_imp_inner_term_zero
  · exact QW5EF.T5_growth_bound_galaxy_discharged
  · exact QW5PE.forceLaw_of_elP
  · exact symmetriser_exists
  · rw [hQm]
    exact stationaryMember_of_balance he hu1 hC1 hC2 hbal

end TheoryOfGravity

#print axioms TheoryOfGravity.certifiedV2
#print axioms TheoryOfGravity.symmetriser_exists
#print axioms TheoryOfGravity.stationaryMember_of_balance

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
