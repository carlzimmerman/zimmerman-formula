import FPC1_A9
import FPC1_A11
import FPC1_BH
import Mathlib.Analysis.Calculus.MeanValue

/-!
# FPC1 addendum A15 ("FS") — the static sector reassembled without the background slot

Lane FPC1 (criteria `FROZEN_CRITERIA_FS.md`). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED; kappa = 1/2 here is a consequence of the vacuum postulate,
which is equivalent to it (`FPC1.T4_iff`). Footings never pooled. The cold component is cold dark energy.

`ClosedPremises` carries a global background `E : EinsteinFRW`; a global one has no positive matter density (A13). The
static sector is stated here so that it does not read that slot:

* S1 `StaticPremises`: the first principles, the density (continuous, >= 0 on [0, inf), A9's `SuppAtZero`), A9's free
  constants C, Lambda of `Aof`, no slip for the CONSTRUCTED potential, the screen slope m, the clock fields. No
  background, no `SphData`, no `ActionStatic`, no `ColdTermAbsent`, no `M_pos`: those are built (A9).
* S2 `carrier SP E0` (A9's `closedPremises_of_density_fp`), `StaticHolds` (every conjunct of `closed_chain` that does
  not read the background), `T8_split` (T8Holds = static part + background part, both directions, nothing hidden),
  `static_chain`, `static_indep` (`Iff.rfl`), `static_chain_nonempty`.
* S3 `sphere_holds`: density, A9's potential and enclosed mass, M > 0 (A9 `M_pos_of_sph`), uniqueness (A9
  `E4_unique`).
* S4 `pot_strictMono` (mean value theorem: `strictMonoOn_of_deriv_pos`), `held_class_holds` (A11 L5, L3, L4 on the
  constructed sphere).
* S5 `one_stiffness_seam`. S6 `static_chain_bh`. S7 `static_consistent`, `static_full`.

Rule 6 enters through A9's definition `Aof` (mu_K := 0): named here, never a hidden field. S5 is a limit, not a
derivation of rule 6.
-/

open Filter Topology Real Set MeasureTheory

namespace FPC1FS

open DRV1 FPC1 FPC1A5 FPC1Closed FPC1A9

/-! ## S1: the premises of the static sector -/

/-- **THE STATIC PREMISES** (ledger types in `RESULT_FS.md`) -/
structure StaticPremises extends FirstPrinciples where
  /-- EXISTENCE / REGULARITY (the system's input): the density -/
  ρ : ℝ → ℝ
  /-- EXISTENCE / REGULARITY: continuity of the density (A9 E2) -/
  ρ_cont : Continuous ρ
  /-- EXISTENCE / REGULARITY (positivity): rho >= 0 on [0, inf) -/
  ρ_nonneg : ∀ s, 0 ≤ s → 0 ≤ ρ s
  /-- EXISTENCE / REGULARITY: A9's `SuppAtZero` (every ball about the centre holds positive density) -/
  ρ_supp : SuppAtZero ρ
  /-- PRINCIPLE (free constant of L_static, A9's `Aof`): the offset C -/
  C : ℝ
  /-- PRINCIPLE (free constant of L_static, A9's `Aof`): Lambda -/
  Λ : ℝ
  /-- EXISTENCE / REGULARITY: the lensing potential's radial derivative -/
  dΦ : ℝ → ℝ
  /-- CITED STEP (P12 no slip) for the CONSTRUCTED potential (as A9's `closedPremises_of_density_fp` takes it) -/
  noSlip : P12NoSlip (deriv (phiOf a0 (4 * π * G) 0 ρ)) dΦ
  /-- RULE (the screen key, P14) in A2's Yukawa form -/
  m : ℝ
  m_pos : 0 < m
  m_lt_one : m < 1
  /-- EXISTENCE / REGULARITY: the clock sector's fields (A6's `Fld`) -/
  clock : FPC1A6.Fld
  /-- EXISTENCE / REGULARITY: Phi, xi, chi smooth (A6's `SmF`) -/
  clock_smooth : FPC1A6.SmF clock

/-! ## S2: the carrier and the static conclusion -/

/-- the carrier: A9's `closedPremises_of_density_fp` at SP's data and a background E0 (the background enters only
    the slot `E`; the static conclusion does not read it, `static_indep`) -/
noncomputable def carrier (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) : ClosedPremises :=
  closedPremises_of_density_fp SP.toFirstPrinciples E0 SP.C SP.Λ SP.ρ SP.ρ_cont SP.ρ_nonneg SP.ρ_supp SP.dΦ
    SP.noSlip SP.m SP.m_pos SP.m_lt_one SP.clock SP.clock_smooth

section CarrierFacts

variable (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X)

theorem carrier_fp : (carrier SP E0).toFirstPrinciples = SP.toFirstPrinciples := rfl
theorem carrier_A : (carrier SP E0).A = Aof SP.toFirstPrinciples SP.C SP.Λ := rfl
/-- rule 6 as it enters: the carrier's stiffness is 0 by A9's definition `Aof` -/
theorem carrier_μK : (carrier SP E0).A.μK = 0 := rfl
theorem carrier_K : (carrier SP E0).A.K = 4 * π * SP.G := rfl
theorem carrier_a0 : (carrier SP E0).A.a0 = SP.a0 := rfl
theorem carrier_ρ : (carrier SP E0).S.ρ = SP.ρ := rfl
theorem carrier_φ : (carrier SP E0).S.φ = phiOf SP.a0 (4 * π * SP.G) 0 SP.ρ := rfl
theorem carrier_M : (carrier SP E0).S.M = Menc 0 SP.ρ := rfl
theorem carrier_footing : (carrier SP E0).footing = SP.footing := rfl
theorem carrier_E : (carrier SP E0).E = E0 := rfl

end CarrierFacts

/-- the static conjuncts of `T6Holds` (FPC1_A1), for P's principles and the built sphere: items (0)-(7) and (10) -/
def T6Static (P : ClosedPremises) : Prop :=
    (∀ x : ℝ, 0 < x → P.μq x = muB x) ∧ (∀ s : ℝ, 0 ≤ s → P.Fq s = F s) ∧
    (∀ r, 0 < r → P.capSphere.g r = nuB (P.capSphere.gN r / P.a0) * P.capSphere.gN r) ∧
    (∀ r, 0 < r → P.capSphere.g r ^ 2 / (P.a0 + P.capSphere.g r) = P.capSphere.gN r) ∧
    (∀ r, 0 < r → 0 ≤ P.capSphere.g r - P.capSphere.gN r ∧ P.capSphere.g r - P.capSphere.gN r ≤ P.a0) ∧
    (∀ r, 0 < r → P.capSphere.g r =
      (nuB (P.capSphere.gN r / P.a0) * Real.sqrt (P.capSphere.gN r / P.a0)) * Real.sqrt (P.capSphere.gN r * P.a0)) ∧
    (∀ M : ℝ, 0 < M → Tendsto (fun r : ℝ => ((P.G * M / r) * nuB (P.G * M / (r ^ 2 * P.a0))) ^ 2) atTop
      (𝓝 (P.G * M * P.a0))) ∧
    (∀ r, 0 < r →
      HasDerivAt (fun s => (nuB (P.G * P.capSphere.M s / (s ^ 2 * P.a0)) - 1) * P.capSphere.M s)
        (4 * π * r ^ 2 * rhoPh P.G P.a0 r (P.capSphere.ρ r) (P.G * P.capSphere.M r / (r ^ 2 * P.a0))) r ∧
      0 ≤ rhoPh P.G P.a0 r (P.capSphere.ρ r) (P.G * P.capSphere.M r / (r ^ 2 * P.a0))) ∧
    ClosedValue P.footing P.a0 P.c P.H0 P.ΩΛ ∧ (5.7888 < Zfoot ∧ Zfoot < 5.7889) ∧
    (∀ r gN : ℝ, r < P.Lstar → P.screen.field P.a0 r gN = gN) ∧
    (∀ r gN : ℝ, P.Lstar ≤ r → P.screen.field P.a0 r gN = nuB (gN / P.a0) * gN)

/-- the background conjuncts of `T6Holds`: items (8) dust dilution and (9) the expansion, on P.E -/
def T6Background (P : ClosedPremises) : Prop :=
    (∀ t, P.E.toBackground.n t = P.E.toBackground.n 0 / P.E.toBackground.a t ^ 3) ∧
    (∀ t, P.E.toBackground.H t ^ 2 / P.H0 ^ 2 =
      (1 + P.X) * (P.E.toBackground.n 0 / rhoCrit P.G P.H0) / P.E.toBackground.a t ^ 3
        + P.E.toBackground.ρL / rhoCrit P.G P.H0)

/-- the static conjuncts of `T8Holds`: T6's static items, lensing (P12), rule 5 (P15), rule 6's joint (P16), the
    three PN rows (P13) -/
def T8Static (P : ClosedPremises) : Prop :=
    T6Static P ∧
    (∀ r, 0 < r → (P.dΦ r + P.capSphere.g r) / 2 = nuB (P.capSphere.gN r / P.a0) * P.capSphere.gN r) ∧
    (∀ Mb Mtot : ℝ, 0 < Mb → P15CountedOnce P.X Mb Mtot →
      Mtot = (1 + P.X) * Mb ∧ Mb / Mtot = 1 / (1 + P.X) ∧ Mb / Mtot = 100 / 641) ∧
    (∀ J : P16Joint, J.H0 = P.H0 → ∀ (Mb : ℝ) (Mph : ℝ → ℝ),
      J.outer (P.X * Mb) Mph J.R3 = Mph J.R3 ∧
      (ContinuousAt Mph J.R3 →
        ContinuousAt (fun r => if r ≤ J.R3 then Mph r else J.outer (P.X * Mb) Mph r) J.R3) ∧
      (Monotone Mph → Mph J.R3 ≤ P.X * Mb →
        Monotone (fun r => if r ≤ J.R3 then Mph r else J.outer (P.X * Mb) Mph r)) ∧
      Tendsto (J.outer (P.X * Mb) Mph) atTop (𝓝 (P.X * Mb)) ∧
      Tendsto (fun r => P.X * Mb * J.S r) atTop (𝓝 (P.X * Mb)) ∧
      (0 < J.vstar0 → ∀ z1 z2 : ℝ, 0 < J.Hz z1 → J.Hz z1 ≤ J.Hz z2 → J.vstar z2 ≤ J.vstar z1)) ∧
    (∀ c1 c3 c4 KB c14 : ℝ, P13ClockMap c1 c3 c4 KB c14 → KB ≠ 0 → alpha1FJ c1 c3 c4 = -4 * c14) ∧
    (∀ c1 c2 c3 c4 KB c14 : ℝ, P13ClockMap c1 c3 c4 KB c14 → KB ≠ 0 → c2 ≠ 0 → 2 - c14 ≠ 0 →
      alpha2FJ c1 c2 c3 c4 = alpha2closed c14 c2) ∧
    (∀ c1 c3 c4 KB c14 : ℝ, P13ClockMap c1 c3 c4 KB c14 → 1 / (1 - (c1 + c3)) = 1)

/-- the background conjuncts of `T8Holds`: T6's (8), (9), Friedmann and rho_L constant (E), a0 constant in time (A0) -/
def T8Background (P : ClosedPremises) : Prop :=
    T6Background P ∧
    (∀ t, (P.E.a' t / P.E.a t) ^ 2 = 8 * π * P.G / 3 * (P.E.n t + P.X * P.E.n t + P.E.ρL t)) ∧
    (∀ t, P.E.ρL' t = 0 ∧ P.E.ρL t = P.E.ρL 0) ∧
    (∀ t, a0tie (1 / 2) P.c P.G (P.E.ρL t) = a0tie (1 / 2) P.c P.G (P.E.ρL 0)) ∧
    (P.footing = Footing.canonical → P.E.ρL 0 = P.ΩΛ * rhoCrit P.G P.H0 →
      ∀ t, P.a0 = a0tie (1 / 2) P.c P.G (P.E.ρL t)) ∧
    (∀ t, rhoCrit P.G (P.E.toBackground.H t) = P.E.n t + P.X * P.E.n t + P.E.ρL 0)

/-- **S2: T8Holds is exactly its static part and its background part** (both directions: nothing is dropped) -/
theorem T8_split (P : ClosedPremises) : T8Holds P ↔ T8Static P ∧ T8Background P := by
  constructor
  · rintro ⟨⟨h0a, h0b, h1, h2, h3, h4, h5, h6, h7, hZ, h8, h9, h10a, h10b⟩, hE1, hE2, hL, hR5, hR6, hA1, hA2, hA3,
      hP1, hP2, hP3⟩
    exact ⟨⟨⟨h0a, h0b, h1, h2, h3, h4, h5, h6, h7, hZ, h10a, h10b⟩, hL, hR5, hR6, hP1, hP2, hP3⟩,
      ⟨⟨h8, h9⟩, hE1, hE2, hA1, hA2, hA3⟩⟩
  · rintro ⟨⟨⟨h0a, h0b, h1, h2, h3, h4, h5, h6, h7, hZ, h10a, h10b⟩, hL, hR5, hR6, hP1, hP2, hP3⟩,
      ⟨⟨h8, h9⟩, hE1, hE2, hA1, hA2, hA3⟩⟩
    exact ⟨⟨h0a, h0b, h1, h2, h3, h4, h5, h6, h7, hZ, h8, h9, h10a, h10b⟩, hE1, hE2, hL, hR5, hR6, hA1, hA2, hA3,
      hP1, hP2, hP3⟩

/-- **S2: the static conclusion**: every conjunct of `closed_chain` that does not read the background -/
def StaticHolds (P : ClosedPremises) : Prop :=
  T8Static P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds

/-- the static conclusion by projection from `closed_chain` (nothing re-proved) -/
theorem static_of_closed (P : ClosedPremises)
    (h : T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds) :
    StaticHolds P :=
  ⟨((T8_split P).1 h.1).1, h.2⟩

/-- `closed_chain`'s whole conclusion is the static conclusion and the background part -/
theorem closed_iff_static_background (P : ClosedPremises) :
    (T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds) ↔
      StaticHolds P ∧ T8Background P := by
  rw [T8_split]
  constructor
  · rintro ⟨⟨a, b⟩, c⟩; exact ⟨⟨a, c⟩, b⟩
  · rintro ⟨⟨a, c⟩, b⟩; exact ⟨⟨a, b⟩, c⟩

/-- **S2, THE STATIC CHAIN**: for every background slot E0, the carrier satisfies the static conclusion -/
theorem static_chain (SP : StaticPremises) : ∀ E0 : EinsteinFRW SP.G SP.H0 SP.X, StaticHolds (carrier SP E0) :=
  fun E0 => static_of_closed (carrier SP E0) (closed_chain (carrier SP E0))

/-- **S2: independence of the background**: the static conclusion is the same proposition for any two backgrounds -/
theorem static_indep (SP : StaticPremises) (E1 E2 : EinsteinFRW SP.G SP.H0 SP.X) :
    StaticHolds (carrier SP E1) ↔ StaticHolds (carrier SP E2) := Iff.rfl

/-- a background slot can always be filled (A1 `EinsteinFRW.consistent`, de Sitter, no matter): `static_chain` is not
    vacuous -/
theorem carrier_exists (SP : StaticPremises) : Nonempty (EinsteinFRW SP.G SP.H0 SP.X) :=
  EinsteinFRW.consistent SP.hG SP.X_nonneg (one_pos : (0 : ℝ) < 1)

theorem static_chain_nonempty (SP : StaticPremises) :
    ∃ E0 : EinsteinFRW SP.G SP.H0 SP.X, StaticHolds (carrier SP E0) :=
  let ⟨E0⟩ := carrier_exists SP; ⟨E0, static_chain SP E0⟩

/-! ## S3: existence and uniqueness of the constructed sphere -/

/-- S3 as a proposition -/
def SphereHolds (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) : Prop :=
  (∀ r, 0 < r → (carrier SP E0).S.ρ r = SP.ρ r) ∧
  (carrier SP E0).S.φ = phiOf SP.a0 (4 * π * SP.G) 0 SP.ρ ∧
  (carrier SP E0).S.M = Menc 0 SP.ρ ∧
  (∀ r, 0 < r → (carrier SP E0).S.M r = ∫ s in (0 : ℝ)..r, 4 * π * s ^ 2 * SP.ρ s) ∧
  (∀ r, 0 < r → deriv (carrier SP E0).S.φ r = root SP.a0 (gNof (4 * π * SP.G) 0 SP.ρ r)) ∧
  (∀ r, 0 < r → 0 < (carrier SP E0).S.M r) ∧
  ColdTermAbsent (carrier SP E0).A (carrier SP E0).S.φ (Ioi 0) ∧
  (∀ S2 : SphData (carrier SP E0).A, ColdTermAbsent (carrier SP E0).A S2.φ (Ioi 0) →
    (∀ r, 0 < r → S2.ρ r = SP.ρ r) →
    Tendsto (fun r => S2.M r - (carrier SP E0).S.M r) (𝓝[>] 0) (𝓝 0) →
    ∀ r, 0 < r → deriv S2.φ r = deriv (carrier SP E0).S.φ r)

/-- **S3**: the carrier's sphere has density rho, A9's potential and enclosed mass, M > 0 on r > 0 (A9
    `M_pos_of_sph`), and it is unique given the central mass (A9 `E4_unique`, same hypotheses) -/
theorem sphere_holds (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) : SphereHolds SP E0 := by
  have hcold : ColdTermAbsent (carrier SP E0).A (carrier SP E0).S.φ (Ioi 0) := (carrier SP E0).cold
  refine ⟨fun _ _ => rfl, rfl, rfl, fun r _ => Menc_zero_def SP.ρ r, fun r hr => ?_,
    M_pos_of_sph _ _ hcold, hcold, ?_⟩
  · exact deriv_phiOf SP.ρ_cont SP.a0 (4 * π * SP.G) 0 hr
  · intro S2 h2 hρ hM r hr
    exact E4_unique (carrier SP E0).A S2 (carrier SP E0).S h2 hcold (fun r hr => hρ r hr) hM r hr

/-! ## S4: the held-clock class on the constructed sphere -/

/-- the constructed potential (the carrier's phi) -/
noncomputable def pot (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) : ℝ → ℝ := (carrier SP E0).S.φ

theorem pot_eq (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) :
    pot SP E0 = phiOf SP.a0 (4 * π * SP.G) 0 SP.ρ := rfl

theorem pot_hasDeriv (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (pot SP E0) (gof SP.a0 (4 * π * SP.G) 0 SP.ρ r) r :=
  phiOf_hasDeriv SP.ρ_cont SP.a0 (4 * π * SP.G) 0 hr

theorem pot_continuousOn (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) :
    ContinuousOn (pot SP E0) (Ioi 0) :=
  fun _ hr => (pot_hasDeriv SP E0 hr).continuousAt.continuousWithinAt

/-- **S4**: the constructed potential is strictly increasing on (0, inf): its derivative is A9's field g > 0
    (`SphData.g_pos` of `sphOf`), and the mean value theorem (`strictMonoOn_of_deriv_pos`) -/
theorem pot_strictMono (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) :
    StrictMonoOn (pot SP E0) (Ioi 0) := by
  refine strictMonoOn_of_deriv_pos (convex_Ioi 0) (pot_continuousOn SP E0) ?_
  intro x hx
  rw [interior_Ioi] at hx
  exact (carrier SP E0).S.g_pos x hx

theorem shell_sub {r1 r2 : ℝ} (h1 : 0 < r1) : Icc r1 r2 ⊆ Ioi (0 : ℝ) :=
  fun _ hx => lt_of_lt_of_le h1 hx.1

/-- S4 as a proposition (Phi := the constructed potential) -/
def HeldClassHolds (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) : Prop :=
  StrictMonoOn (pot SP E0) (Ioi 0) ∧
  (∀ r1 r2 : ℝ, 0 < r1 → r1 < r2 →
    (∀ μ K C : ℝ, K ≠ 0 → 0 < C →
      ((∀ r ∈ Icc r1 r2, FPC1A11.dens (FPC1A11.fq μ K) C (pot SP E0) r = 0) ↔ μ = 0)) ∧
    (∀ (f : ℝ → ℝ) (C : ℝ), 0 < C →
      ((∀ r ∈ Icc r1 r2, FPC1A11.dens f C (pot SP E0) r = 0) ↔
          ∀ q ∈ Icc (FPC1A11.Qh C (pot SP E0) r2) (FPC1A11.Qh C (pot SP E0) r1), deriv f q = 0) ∧
        FPC1A11.Qh C (pot SP E0) r1 / FPC1A11.Qh C (pot SP E0) r2 = Real.exp |pot SP E0 r2 - pot SP E0 r1| ∧
        1 < Real.exp |pot SP E0 r2 - pot SP E0 r1|)) ∧
  (∀ (f : ℝ → ℝ) (C : ℝ), 0 < C → MonotoneOn (deriv f) (Ioi 0) →
    ∀ r re : ℝ, 0 < r → r ≤ re → FPC1A11.dens f C (pot SP E0) re ≤ FPC1A11.dens f C (pot SP E0) r) ∧
  (∀ (f : ℝ → ℝ) (Qd C : ℝ), FPC1A11.OneSided f Qd → 0 < C → ∀ r re : ℝ, 0 < r → r ≤ re →
    0 ≤ pot SP E0 re - pot SP E0 r ∧
    (FPC1A11.dens f C (pot SP E0) r = 0 ↔
      FPC1A11.Qh C (pot SP E0) re * Real.exp (pot SP E0 re - pot SP E0 r) ≤ Qd))

/-- **S4**: A11's held-clock class (L5, L3, L4) instantiated on the constructed sphere -/
theorem held_class_holds (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) : HeldClassHolds SP E0 := by
  have hm := pot_strictMono SP E0
  have hc := pot_continuousOn SP E0
  refine ⟨hm, fun r1 r2 h1 h12 => ⟨fun μ K C hK hC => ?_, fun f C hC => ?_⟩, fun f C hC hmono r re hr hre => ?_,
    fun f Qd C hf hC r re hr hre => ⟨?_, FPC1A11.L4_one_sided hf hC⟩⟩
  · exact FPC1A11.L5_absent_iff_mu_zero hK hC h12 (Or.inl (hm.mono (shell_sub h1)))
  · exact FPC1A11.L3_absent_iff_flat_mono hC h12 (hc.mono (shell_sub h1)) (hm.mono (shell_sub h1))
  · exact FPC1A11.L4_dense_side hC hmono (hm.monotoneOn hr (lt_of_lt_of_le hr hre) hre)
  · have := hm.monotoneOn hr (lt_of_lt_of_le hr hre) hre
    linarith

/-! ## S5: the one-stiffness seam -/

/-- K = 4 pi G is non-zero (from the principles: G > 0) -/
theorem K_ne_zero (SP : StaticPremises) : (4 * π * SP.G : ℝ) ≠ 0 := by
  have := Real.pi_pos; have := SP.hG; positivity

/-- S5 as a proposition, at a stiffness muc -/
def SeamHolds (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) (μc : ℝ) : Prop :=
  μc ≠ (carrier SP E0).A.μK ∧
  ((4 * π * SP.G : ℝ) ≠ 0 ∧ (carrier SP E0).A.K = 4 * π * SP.G) ∧
  (∀ r1 r2 : ℝ, 0 < r1 → r1 < r2 → ∀ C : ℝ, 0 < C →
    ∃ r ∈ Icc r1 r2, FPC1A11.dens (FPC1A11.fq μc (4 * π * SP.G)) C (pot SP E0) r ≠ 0) ∧
  (∀ C r : ℝ, FPC1A11.dens (FPC1A11.fq (carrier SP E0).A.μK (4 * π * SP.G)) C (pot SP E0) r = 0) ∧
  (∀ (f : FPC1A6.Fld) (C μ : ℝ), (FPC1BH.Falling f ∨ FPC1BH.Held f C) → FPC1BH.LawOn f →
    FPC1BH.ColdAbsent (carrier SP E0).A.K μ f → μ = 0) ∧
  (∀ S : SphData (carrier SP E0).A, ColdTermAbsent (carrier SP E0).A S.φ (Ioi 0) ↔ (carrier SP E0).A.μK = 0) ∧
  ColdTermAbsent (carrier SP E0).A (carrier SP E0).S.φ (Ioi 0)

/-- **S5, THE ONE-STIFFNESS SEAM.** (a) a positive stiffness muc is not the carrier's (which is 0, rule 6 through
    `Aof`); (b) at muc the record's quadratic cold term on a held clock has a point of non-zero density in every shell
    of the constructed sphere, for every C > 0 (K = 4 pi G != 0 from G > 0); at the carrier's stiffness the density
    is 0 everywhere; (c) A8's `no_third_static_option` and A5's `L5_cold_iff_muK_zero` for the carrier. The static
    sector holds at stiffness 0, a cold sector that exists needs a positive stiffness, and on a held clock these
    cannot be one constant. A limit, not a derivation of rule 6. -/
theorem one_stiffness_seam (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) (μc : ℝ) (hμc : 0 < μc) :
    SeamHolds SP E0 μc := by
  have hK := K_ne_zero SP
  refine ⟨?_, ⟨hK, rfl⟩, ?_, ?_, ?_, fun S => L5_cold_iff_muK_zero _ S, (carrier SP E0).cold⟩
  · rw [carrier_μK]; exact hμc.ne'
  · intro r1 r2 h1 h12 C hC
    by_contra hno
    push Not at hno
    have h0 := ((held_class_holds SP E0).2.1 r1 r2 h1 h12).1 μc _ C hK hC
    exact hμc.ne' (h0.1 hno)
  · intro C r
    rw [carrier_μK]
    unfold FPC1A11.dens
    rw [(FPC1A11.fq_deriv hK _).deriv]
    simp [FPC1A11.fq']
  · intro f C μ hst hL hc
    exact FPC1BH.no_third_static_option (carrier SP E0).A.K_pos.ne' hst hL hc

/-! ## S6: with the black-hole block -/

/-- **S6**: the static conclusion and A8's black-hole block, for any hole premises over the carrier -/
theorem static_chain_bh (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X)
    (B : FPC1BH.BHPremises (carrier SP E0)) :
    StaticHolds (carrier SP E0) ∧ FPC1BH.BHHolds (carrier SP E0) B :=
  ⟨static_chain SP E0, FPC1BH.bh_holds _ B⟩

/-! ## The static sector in one statement -/

/-- **THE STATIC SECTOR**: S2, S3, S4 and S5 (every positive stiffness) for one set of static premises and any
    background slot -/
theorem static_sector (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) :
    StaticHolds (carrier SP E0) ∧ SphereHolds SP E0 ∧ HeldClassHolds SP E0 ∧
      ∀ μc : ℝ, 0 < μc → SeamHolds SP E0 μc :=
  ⟨static_chain SP E0, sphere_holds SP E0, held_class_holds SP E0, one_stiffness_seam SP E0⟩

/-! ## S7: one witness per footing -/

/-- **S7**: static premises exist on each footing (FPC1 `T6_consistent`'s principles, placeholder numbers, not data;
    rho = 1, C = Lambda = 0, dPhi := the constructed g, m = 1/2, A6's `f0`) -/
theorem static_consistent (f : Footing) : ∃ SP : StaticPremises, SP.footing = f := by
  obtain ⟨FP, hf, -, -⟩ := T6_consistent f
  exact ⟨{ toFirstPrinciples := FP
           ρ := fun _ => 1
           ρ_cont := one_cont
           ρ_nonneg := one_nonneg'
           ρ_supp := one_supp
           C := 0
           Λ := 0
           dΦ := deriv (phiOf FP.a0 (4 * π * FP.G) 0 (fun _ => 1))
           noSlip := fun _ _ => rfl
           m := 1 / 2
           m_pos := by norm_num
           m_lt_one := by norm_num
           clock := FPC1A6.f0
           clock_smooth := FPC1A6.f0_smooth }, hf⟩

/-- **S7 with the full conclusion**: on each footing, static premises, a background slot, and S2, S3, S4, S5 at
    muc = 1, S6 with A8's witness hole -/
theorem static_full (f : Footing) :
    ∃ SP : StaticPremises, SP.footing = f ∧ ∃ E0 : EinsteinFRW SP.G SP.H0 SP.X,
      StaticHolds (carrier SP E0) ∧ SphereHolds SP E0 ∧ HeldClassHolds SP E0 ∧ SeamHolds SP E0 1 ∧
      (StaticHolds (carrier SP E0) ∧ FPC1BH.BHHolds (carrier SP E0) (FPC1BH.bhWitness (carrier SP E0))) := by
  obtain ⟨SP, hf⟩ := static_consistent f
  obtain ⟨E0⟩ := carrier_exists SP
  exact ⟨SP, hf, E0, static_chain SP E0, sphere_holds SP E0, held_class_holds SP E0,
    one_stiffness_seam SP E0 1 one_pos, static_chain_bh SP E0 _⟩

end FPC1FS

#print FPC1FS.StaticPremises

#print axioms FPC1FS.StaticPremises
#print axioms FPC1FS.carrier
#print axioms FPC1FS.carrier_fp
#print axioms FPC1FS.carrier_A
#print axioms FPC1FS.carrier_μK
#print axioms FPC1FS.carrier_K
#print axioms FPC1FS.carrier_a0
#print axioms FPC1FS.carrier_ρ
#print axioms FPC1FS.carrier_φ
#print axioms FPC1FS.carrier_M
#print axioms FPC1FS.carrier_footing
#print axioms FPC1FS.carrier_E
#print axioms FPC1FS.T6Static
#print axioms FPC1FS.T6Background
#print axioms FPC1FS.T8Static
#print axioms FPC1FS.T8Background
#print axioms FPC1FS.T8_split
#print axioms FPC1FS.StaticHolds
#print axioms FPC1FS.static_of_closed
#print axioms FPC1FS.closed_iff_static_background
#print axioms FPC1FS.static_chain
#print axioms FPC1FS.static_indep
#print axioms FPC1FS.carrier_exists
#print axioms FPC1FS.static_chain_nonempty
#print axioms FPC1FS.SphereHolds
#print axioms FPC1FS.sphere_holds
#print axioms FPC1FS.pot
#print axioms FPC1FS.pot_eq
#print axioms FPC1FS.pot_hasDeriv
#print axioms FPC1FS.pot_continuousOn
#print axioms FPC1FS.pot_strictMono
#print axioms FPC1FS.shell_sub
#print axioms FPC1FS.HeldClassHolds
#print axioms FPC1FS.held_class_holds
#print axioms FPC1FS.K_ne_zero
#print axioms FPC1FS.SeamHolds
#print axioms FPC1FS.one_stiffness_seam
#print axioms FPC1FS.static_chain_bh
#print axioms FPC1FS.static_sector
#print axioms FPC1FS.static_consistent
#print axioms FPC1FS.static_full
