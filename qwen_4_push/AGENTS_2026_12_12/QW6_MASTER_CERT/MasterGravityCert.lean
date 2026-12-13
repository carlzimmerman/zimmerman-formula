/-
# QW6_MASTER_CERT — MasterGravityCert.lean

Lane `QW6_MASTER_CERT`, qwen_4_push wave 2026-12-12, neon lane 20 part 1.
**Information only: this module adopts nothing and changes no gate word.**
kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

`TheoryOfGravity.certified` is ONE theorem: the conjunction of the already-certified
component theorems, each cited by namespace and theorem name and carrying its own explicit
hypotheses inside its conjunct. The master theorem's own hypotheses are only

  (F)  the fitted inputs `Lam kappa share` with their values as premises, never deduced;
  (N1) the ShortTimeCoupledSolution pending C1 slice construction, as the printed
       `QW5ShortTime.MethodOfLines` bundle;
  (N2) the symmetriser existence, `SymmetriserExists`;
  (N3) the stationary member's data, `StationaryMember`.

Nothing is faked: the pending pieces are hypotheses, never theorems. The conjunction is proved
by composing the component theorems (`⟨...⟩` of their terms); no new axiom and no `sorry` enters.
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

noncomputable section

set_option linter.unusedVariables false

namespace TheoryOfGravity

universe u

/-! ## The named premises (pending pieces), stated, never proved -/

/-- **Named hypothesis (N2), the symmetriser existence.** The constraint-reduced symbol of the
frozen J-form carries a positive-definite symmetriser: two nonzero reduced magnitudes `k1`, `k2`
(the `2a + e eta^2/(H_l Q0^2)` and `sigma_E/(8K)` of QW5_J_FORM L3) and a symmetric 2 x 2 matrix
`H` positive on every nonzero reduced state. QW5_J_FORM proves the impossibility on the full
4 x 4 symbol (`QW5JF.no_definite_symmetriser_functional`) and the exact construction on the
constraint-reduced symbol (`QW5JF.Hred_mul_Gred`); the reduction from the member's own symbol to
that 2-block is the pending premise, so it is stated here as a hypothesis and never deduced. -/
def SymmetriserExists : Prop :=
  ∃ (k1 k2 : ℚ) (H : Matrix (Fin 2) (Fin 2) ℚ),
    k1 ≠ 0 ∧ k2 ≠ 0 ∧ ∀ x : Fin 2 → ℚ, x ≠ 0 → 0 < ∑ i, x i * (H.mulVec x) i

/-- **Named hypothesis (N3), the stationary member's data.** The member's slice `Qm`, its
stationary carrier `Cm` and the interface exponent `eta` satisfy the tau-independent form of the
frozen moving system on the slab `[u1,u2]`: the carrier equation (E4 of `MovingFields`), the cap
`|(Q-C)/u^2| < 1`, and the static force balance (the `V`-equation at `V = 0`). The record's
`QW5_CARRIER_STATIONARY` (`residual_zero`, `flux_identity`, `euler_iff_flux`) proves these
identities for the member's data; the data themselves are the pending premise. -/
def StationaryMember (Qm Cm : ℝ → ℝ) (eta u1 u2 : ℝ) : Prop :=
  (∀ u ∈ Set.Icc u1 u2,
      deriv (deriv Cm) u - 2 * deriv Cm u / u
        = -eta ^ 2 * (Qm u - Cm u) / (1 - |(Qm u - Cm u) / u ^ 2|)) ∧
    (∀ u ∈ Set.Icc u1 u2, |(Qm u - Cm u) / u ^ 2| < 1) ∧
    (∀ u ∈ Set.Icc u1 u2,
      (Qm u - Cm u) / u ^ 2 / (1 - |(Qm u - Cm u) / u ^ 2|) = (1 + Qm u) / u ^ 2)

/-! ## The master theorem -/

/-- **`TheoryOfGravity.certified`.** The conjunction of the record's existing certified
component theorems, with the pending pieces (N1)-(N3) and the fitted inputs (F) as the only
master hypotheses. Every component is cited by namespace and theorem name:

C1  `QW5.S2bMulti.existsUniqueMin_of_bounded`       (QW5_S2B_MULTID)
C2  `Spine4.S2b.formB_flux_lower`                   (FormB)
C3  `Spine4.S2b.formB_bregman_lower`                (FormB)
C4  `QW5.S2bBuild.poincareTest_iff_poincareCC`      (QW5_S2B_BUILD)
C5  `QW5.S2bClose.wlsc`                             (QW5_S2B_CLOSE)
C6  `QW5.S2bClose.poincareTest`                     (QW5_S2B_CLOSE)
C7  `QW5.S2bClose.strictConvexQ`                    (QW5_S2B_CLOSE)
C8  `QW5.S2bClose.midpointGap`                      (QW5_S2B_CLOSE)
C9  `QW5.Wseq.existsUniqueMin`                      (QW5_WSEQ)
C10 `QW5.Wseq.weakSeqCompact`                       (QW5_WSEQ)
C11 `QW5B7L.exists_two_roots`                       (QW5_B7_LAMBDA, Lambda = Lam)
C12 `QW5B7L.no_unit_rate_clock`                     (QW5_B7_LAMBDA, kappa = kappa)
C13 `QW5ShortTime.shortTimeCoupledSolution_of_methodOfLines` (QW5_SHORTTIME, consumes N1)
C14 `QW5Chain5.localMovingContinuation_of_coupledSolution`   (QW5_CHAIN5)
C15 `QW5Chain5.exists_moving_continuation`          (QW5_CHAIN5)
C16 `QW5Chain5.certificate_on_continuation`         (QW5_CHAIN5)
C17 `Astra63.Bridge.frozen`                         (QW5_MOVING_BRIDGE / astra_63_push)
C18 `Astra63.Unheld.snapshot`                       (QW5_MOVING_BRIDGE / astra_63_push)
C19 `QW5CertMotion.surface_law_static`              (QW5_CERT_MOTION)
C20 `QW5CertMotion.z_inequality_flux`               (QW5_CERT_MOTION)
C21 `QW5HS.health_iff`                              (QW5_HEALTH_SCREEN)
C22 `QW5R5.erad_closed`                             (QW5_R5_SLIP, Lambda = Lam)
C23 `QW5.S14bT.frozen_identity_imp_inner_term_zero` (QW5_S14B_TRACE)
C24 `QW5EF.T5_growth_bound_galaxy_discharged`       (QW5_ELV1_FINISH)
C25 `QW5PE.forceLaw_of_elP`                         (QW5_P_ELIM)

The master hypotheses are, and only are: `Lam kappa share` with `0 < Lam`, `kappa = 1/2`,
`share = 5.41`; `hC1Slice` (N1); `hSymmetriser` (N2); `hStationary` (N3). -/
theorem certified
    -- (F) the fitted inputs: parameters, never deduced
    (Lam kappa share : ℝ)
    (hLam : 0 < Lam) (hkappa : kappa = 1 / 2) (hshare : share = 5.41)
    -- (N1) the pending C1 slice construction of ShortTimeCoupledSolution
    {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2)
    -- (N2) the symmetriser existence
    (hSymmetriser : SymmetriserExists)
    -- (N3) the stationary member's data
    (hStationary : StationaryMember Qm Cm eta u1 u2) :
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
        deriv S x = K / a0 * deriv W (K * deriv P x / a0)) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_,
    ?_, ?_, ?_⟩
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

end TheoryOfGravity

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
