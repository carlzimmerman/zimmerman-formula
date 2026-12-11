import GRAVCERT_Horizon
import GRAVCERT_Jstress
import FPC1_FULL
import FPC1_BH

/-!
# GRAVCERT — the gravity certification

One explicit premise structure `GravPremises` extends FPC1 A16's `FullPremises` with the black-hole
chart data (the action's P-sector stiffness `gam`, the clock stiffness `mu_K`, the hole's mass and
Lambda, the law's `W` and `F`, and the one named premise `HilbertVariationAll` = Carroll
gr-qc/9712019v1 eq. (4.66) on the horizon-inclusive PG chart).

The master theorem `gravity_certified` asserts, from that premise list alone:

* `PremiseList`: P1-P7 explicitly (the action's reduced equations; Einstein's equation; the matter
  and chart data; regularity; the vacuum postulate; kappa = 1/2 and X = 5.41; the footing, L* and
  the S18-chart locator).
* `GravityConsequences`: FPC1 A16's whole `full_chain` (the FRW background, the clock on it, the
  static sector for every background slot, the one-stiffness seam, the Jeans relation, A7's scope).
* `BHChart`: BHS1 A6's `SolvesA` (the published S18-chart on `D6 (US M Lam)`) AND the same field
  equations on the horizon-inclusive chart `D6 Uall` including every `f = 0` and the interior.
* `BHObservables`: BHS1's Killing horizon, sound horizon, photon sphere, shadow and r_M at the chart's
  own mass, G and a0.
* `HorizonChart`: the PG chart through the horizon with the falling clock (unit timelike at `f = 0`)
  and the held clock's no-go (the degeneracy proof and the J-stress divergence at `r -> 2M+`).
* `Boundary`: the exact negative statements that bound the certification (the held clock's
  law-zone no-third-option; the horizon at r = 2M).

The one statement outside Lean is the cited Carroll (4.66), carried as the field `hilbert`.  kappa = 1/2,
5.41 and L* stay FITTED; footings are never pooled; nothing is adopted and no gate word is changed.
-/

namespace GRAVCERT

open Filter Topology Real Set
open BHS1.A5

noncomputable section

/-- **THE GRAVITY PREMISES**: FPC1 A16's `FullPremises` plus the black-hole chart data.  The chart
    is the Painleve-Gullstrand chart of the stealth Schwarzschild-de Sitter hole; `gam` is the
    action's `gamma_L` (on the record `K L*^2/2`, but the stealth solution holds for every gamma);
    `muK` is the clock stiffness; `W`, `F` are the law's functions; `ELgrav` is the gravity
    Euler-Lagrange expression identified by the one cited Hilbert variation (Carroll 4.66). -/
structure GravPremises extends FPC1Full.FullPremises where
  /-- MEASURED: the hole's mass -/
  Mbh : ℝ
  Mbh_pos : 0 < Mbh
  /-- MEASURED: the hole's cosmological constant (geometric units) -/
  Lam : ℝ
  Lam_nonneg : 0 ≤ Lam
  /-- RULE: the Painleve sign `s = +-1` -/
  s : ℝ
  s_sq : s ^ 2 = 1
  /-- PRINCIPLE: the clock's stiffness on the chart -/
  muK : ℝ
  muK_nonneg : 0 ≤ muK
  /-- PRINCIPLE: the action's P-sector stiffness `gamma_L` (on the record `K L*^2/2`) -/
  gam : ℝ
  /-- RULE: the law's `W` and `F` (the P-sector and the `sigma` kinetic term) -/
  W : ℝ → ℝ
  F : ℝ → ℝ
  dF0 : ℝ
  W_deriv : HasDerivAt W 0 0
  W_zero : W 0 = 0
  F_deriv : HasDerivAt F dF0 0
  F_zero : F 0 = 0
  /-- CITED STEP: the gravity Euler-Lagrange expression `ELgrav` -/
  ELgrav : Fin 4 → Fin 4 → BHS1.A5.X → ℝ
  /-- **THE ONE NAMED PREMISE**: Hilbert's variation, Carroll gr-qc/9712019v1 eq. (4.66), on the
      horizon-inclusive PG chart `D6 Uall` (the same equation as BHS1 A6's `HilbertVariation`,
      whose domain is the smaller `D6 (US M Lam)`). -/
  hilbert : Horizon.HilbertVariationAll s Mbh Lam (4 * π * G) ELgrav

/-- `K = 4 pi G` on the chart, tied to the chain's G. -/
def Kbh (P : GravPremises) : ℝ := 4 * π * P.toFullPremises.G

/-! ## P1-P7: the premise list, explicit -/

/-- **P1 (the action)**: the clock's equation of the reduced action `N a^3 f(tau'/N)` on `I`, and
    the action's conserved charge `a^3 n = X B0` on `I` (both are A16 `FullPremises` fields /
    theorems). -/
def P1_action (P : GravPremises) : Prop :=
  (∀ t ∈ P.I, FPC1A10.ELtau (FPC1A10.Lred (FPC1A10.fq P.μc (4 * π * P.toFullPremises.G))) P.a P.tau t = 0) ∧
  (∀ t ∈ P.I, P.a t ^ 3 * FPC1A10.nF (FPC1A10.fq P.μc (4 * π * P.toFullPremises.G)) P.a P.tau t =
    P.toFullPremises.X * P.B0)

/-- **P2 (Einstein's equation, ELV1's form)**: `Gup = 8 pi G T` on flat FRW at every point of the
    slab with `y 0 ∈ I`, the content being `rho_L + baryons + the clock's charge`, pressure
    `-rho_L`, the clock's stiff remainder dropped (A16 `efe`). -/
def P2_einstein (P : GravPremises) : Prop :=
  ∀ y : ELV1.FRW.Pt, y 0 ∈ P.I → ∀ μ ν, ELV1.FRW.Gup P.a y μ ν = (8 * π * P.toFullPremises.G) *
    ELV1.FRW.TT P.a (fun t => P.ρL t + (P.B0 / P.a t ^ 3 + P.toFullPremises.X * (P.B0 / P.a t ^ 3)))
      (fun t => -P.ρL t + 0) (y 0) μ ν

/-- **P3 (matter)**: baryon conservation `n_b a^3 = B0`, the clock's share as the initial condition,
    and the law's functions at the chart's stealth point (`W(0) = F(0) = 0`, `W'(0) = 0`,
    `F'(0) = dF0`). -/
def P3_matter (P : GravPremises) : Prop :=
  (∀ t ∈ P.I, P.nb t * P.a t ^ 3 = P.B0) ∧
  P.a 0 ^ 3 * FPC1A10.nF (FPC1A10.fq P.μc (4 * π * P.toFullPremises.G)) P.a P.tau 0 =
    P.toFullPremises.X * P.B0 ∧
  P.W 0 = 0 ∧ P.F 0 = 0 ∧ HasDerivAt P.W 0 0 ∧ HasDerivAt P.F P.dF0 0

/-- **P4 (existence / regularity)**: the time interval, its openness and connectedness, `0 in I`, the
    hole's positivity, Lambda >= 0, and the chain's G, a0 positive. -/
def P4_regularity (P : GravPremises) : Prop :=
  IsOpen P.I ∧ IsPreconnected P.I ∧ (0 : ℝ) ∈ P.I ∧ 0 < P.Mbh ∧ 0 ≤ P.Lam ∧
    0 < P.toFullPremises.G ∧ 0 < P.toFullPremises.a0

/-- **P5 (the tie)**: the vacuum postulate (equivalent to kappa = 1/2, `FPC1.T4_iff`). -/
def P5_tie (P : GravPremises) : Prop :=
  FPC1.VacuumSourced P.toFullPremises.a0 P.toFullPremises.G
    (FPC1.rhoFoot P.toFullPremises.G P.toFullPremises.H0 P.toFullPremises.ΩΛ P.toFullPremises.footing)
    P.toFullPremises.c

/-- **P6 (the fitted constants)**: `kappa = 1/2` through A16's `toFormB` (its `a0` is the chain's
    a0 on the same footing), and `X = 5.41 = 541/100`. -/
def P6_kappa (P : GravPremises) : Prop :=
  P.toFullPremises.X = 541 / 100 ∧
    P.toFullPremises.a0 =
      (P.toFullPremises.toStaticPremises.toFirstPrinciples.toFormB).a0 P.toFullPremises.footing

/-- **P7 (the footing and the S18-chart locator)**: L* positive (FITTED, never selected by this
    theorem), and Hilbert's variation (Carroll 4.66) on the horizon-inclusive chart. -/
def P7_footing (P : GravPremises) : Prop :=
  0 < P.toFullPremises.Lstar ∧ Horizon.HilbertVariationAll P.s P.Mbh P.Lam (Kbh P) P.ELgrav

/-- **THE PREMISE LIST**: P1-P7, each a named field of `GravPremises` (nothing is a Lean `axiom`). -/
structure PremiseList (P : GravPremises) : Prop where
  P1 : P1_action P
  P2 : P2_einstein P
  P3 : P3_matter P
  P4 : P4_regularity P
  P5 : P5_tie P
  P6 : P6_kappa P
  P7 : P7_footing P

theorem premises_hold (P : GravPremises) : PremiseList P where
  P1 := ⟨P.clock_eq, fun _t ht => FPC1Full.charge_eq P.toFullPremises ht⟩
  P2 := P.efe
  P3 := ⟨P.baryons, P.share0, P.W_zero, P.F_zero, P.W_deriv, P.F_deriv⟩
  P4 := ⟨P.I_open, P.I_conn, P.zero_mem, P.Mbh_pos, P.Lam_nonneg, P.toFullPremises.hG,
    P.toFullPremises.a0_pos⟩
  P5 := P.toFullPremises.toStaticPremises.toFirstPrinciples.vac
  P6 := ⟨P.toFullPremises.toStaticPremises.toFirstPrinciples.X_measured,
    FPC1.FirstPrinciples.a0_eq P.toFullPremises.toStaticPremises.toFirstPrinciples⟩
  P7 := ⟨P.toFullPremises.Lstar_pos, P.hilbert⟩

/-! ## The classical anchors (all Lean-proved; quoted, not premises) -/

/-- The classical theorems the master uses, stated at this premise structure.  Every one is proved
    in the imported Lean libraries; the only cited statement is P7's Carroll (4.66). -/
structure ClassicalAnchors (P : GravPremises) : Prop where
  /-- FPC1 A16 `full_chain` (the whole conditional chain) -/
  full_chain : FPC1Full.BackgroundHolds P.toFullPremises ∧
    FPC1Full.ClockFRWHolds P.toFullPremises ∧ FPC1Full.StaticAll P.toFullPremises ∧
    (∀ E0 : FPC1.EinsteinFRW P.toFullPremises.G P.toFullPremises.H0 P.toFullPremises.X,
      FPC1FS.SeamHolds P.toFullPremises.toStaticPremises E0 P.μc) ∧
    FPC1Full.JeansHolds P.toFullPremises ∧ FPC1Closed.ScopeHolds
  /-- BHS1 A5's Einstein identity on the horizon-inclusive PG chart (proved) -/
  pg_einstein : ∀ x ∈ BHS1.A5.D Horizon.Uall, ∀ b c,
    BHS1.A5.Ein (BHS1.A5.vS P.s P.Mbh P.Lam) P.Lam b c x = 0
  /-- BHS1's reduced Hamiltonian identity at the chart's mass (proved) -/
  sds_hamiltonian : ∀ r, r ≠ 0 →
    r * BHS1.fp P.Mbh 0 r + BHS1.f P.Mbh 0 r - 1 + 0 * r ^ 2 = 0

theorem classical_anchors_hold (P : GravPremises) : ClassicalAnchors P where
  full_chain := FPC1Full.full_chain P.toFullPremises
  pg_einstein := fun x hx b c =>
    Horizon.sds_einstein_all P.s_sq P.Mbh_pos P.Lam_nonneg (x := x) hx b c
  sds_hamiltonian := fun r hr => BHS1.hamiltonian P.Mbh 0 r hr

/-! ## M2: the black-hole chart (S18-chart and its horizon extension) -/

/-- **M2**: BHS1 A6's `SolvesA` on the published domain `D6 (US M Lam)`, and the same field
    equations on the horizon-inclusive domain `D6 Uall` (every `f = 0` and the interior), under the
    one Hilbert locator (Carroll 4.66). -/
def BHChart (P : GravPremises) : Prop :=
  Horizon.SolvesAAll P.s P.Mbh P.Lam P.muK P.gam (Kbh P) P.W P.F P.ELgrav ∧
  BHS1.A6.SolvesA P.s P.Mbh P.Lam P.muK P.gam (Kbh P) P.W P.F P.ELgrav

theorem bh_chart_holds (P : GravPremises) : BHChart P :=
  ⟨Horizon.stealth_solves_A_hilbert_all P.s_sq P.Mbh_pos P.Lam_nonneg P.muK P.gam (Kbh P)
      P.W P.F P.dF0 P.W_deriv P.W_zero P.F_deriv P.F_zero P.ELgrav P.hilbert,
   Horizon.s18_chart P.s_sq P.Mbh_pos P.Lam_nonneg P.muK P.gam (Kbh P)
      P.W P.F P.dF0 P.W_deriv P.W_zero P.F_deriv P.F_zero P.ELgrav P.hilbert⟩

/-! ## M3: the black-hole observables at the chart's mass, G and a0 -/

def BHObservables (P : GravPremises) : Prop :=
  BHS1.f P.Mbh 0 (2 * P.Mbh) = 0 ∧
  (∀ c : ℝ, c ≠ 0 → BHS1.f P.Mbh 0 (2 * P.Mbh / c ^ 2) = 1 - c ^ 2 ∧
    ∀ r : ℝ, r ≠ 0 → BHS1.f P.Mbh 0 r = 1 - c ^ 2 → r = 2 * P.Mbh / c ^ 2) ∧
  (3 * (3 * P.Mbh) ^ 2 * (3 * P.Mbh - 2 * P.Mbh) - (3 * P.Mbh) ^ 3 = 0) ∧
  Real.sqrt (27 * P.Mbh ^ 2) = 3 * Real.sqrt 3 * P.Mbh ∧
  BHS1.rM (P.toFullPremises.G * P.Mbh) P.toFullPremises.a0 ^ 2 =
    P.toFullPremises.G * P.Mbh / P.toFullPremises.a0 ∧
  P.toFullPremises.G * P.Mbh / BHS1.rM (P.toFullPremises.G * P.Mbh) P.toFullPremises.a0 ^ 2 =
    P.toFullPremises.a0

theorem bh_observables_hold (P : GravPremises) : BHObservables P := by
  have hM := P.Mbh_pos
  have hG : 0 < P.toFullPremises.G * P.Mbh := mul_pos P.toFullPremises.hG P.Mbh_pos
  refine ⟨BHS1.killing_horizon P.Mbh hM.ne', ?_, BHS1.photon_sphere P.Mbh,
    BHS1.shadow_b P.Mbh hM,
    BHS1.rM_sq (P.toFullPremises.G * P.Mbh) P.toFullPremises.a0 hG P.toFullPremises.a0_pos,
    BHS1.rM_unit (P.toFullPremises.G * P.Mbh) P.toFullPremises.a0 hG P.toFullPremises.a0_pos⟩
  intro c hc
  exact ⟨BHS1.sound_horizon P.Mbh c hM.ne' hc,
    fun r hr h => BHS1.sound_horizon_unique P.Mbh c r hr hc h⟩

/-! ## M4: the weak-field law (the QUMOND/AQUAL reduction), quoted from the static block -/

/-- **M4**: the weak-field law on the carrier, for every background slot: A5's `ActionLawHolds` —
    `AQUALsph`, the forced response `mu = x/(1+x)` (`muB`), the cap identities and the Lagrangian
    `F_q = 2 F_j`.  This is the QUMOND/AQUAL reduction as the record has it; it is not re-derived
    here. -/
def WeakFieldLaw (P : GravPremises) : Prop :=
  ∀ E0 : FPC1.EinsteinFRW P.toFullPremises.G P.toFullPremises.H0 P.toFullPremises.X,
    FPC1Closed.ActionLawHolds (FPC1FS.carrier P.toFullPremises.toStaticPremises E0)

theorem weak_field_law_holds (P : GravPremises) : WeakFieldLaw P :=
  fun E0 => (FPC1FS.static_chain P.toFullPremises.toStaticPremises E0).2.2.1

/-! ## M5: the horizon chart (falling clock regular, held clock impossible) -/

/-- **M5**: the PG chart through the horizon.  The held clock has no regular unit-timelike
    extension at any `f = 0` (the degeneracy proof), its J stress diverges as `r -> 2M+`, and at
    the Schwarzschild horizon `r = 2M` the metric is nondegenerate, the inverse is the written
    inverse, `Q = 1`, the clock is in free fall and the falling clock is unit timelike. -/
def HorizonChart (P : GravPremises) : Prop :=
  (∀ (r0 : ℝ) (c : ℝ → ℝ), 0 < r0 → fS P.Mbh P.Lam r0 = 0 →
    ¬ (∀ r : ℝ, 0 < r → (-(fS P.Mbh P.Lam r)) * (c r) ^ 2 = -1)) ∧
  Tendsto (fun r : ℝ => Horizon.heldJStress P.toFullPremises.a0 (Kbh P) P.Mbh r)
    (𝓝[>] (2 * P.Mbh)) atTop ∧
  (∀ (θ : ℝ) (_hsin : Real.sin θ ≠ 0),
    (let x : BHS1.A5.X := ![0, 2 * P.Mbh, θ, 0]
     BHS1.A6.det4 (fun a b => g (vS 1 P.Mbh 0) a b x) =
        -((2 * P.Mbh) ^ 4 * Real.sin θ ^ 2) ∧
     BHS1.A6.det4 (fun a b => g (vS 1 P.Mbh 0) a b x) ≠ 0 ∧
     (∀ a c : Fin 4, ∑ b, g (vS 1 P.Mbh 0) a b x * gi (vS 1 P.Mbh 0) b c x =
        if a = c then 1 else 0) ∧
     Qc (vS 1 P.Mbh 0) x = 1 ∧
     (∀ m, Acc (vS 1 P.Mbh 0) m x = 0) ∧
     (∑ a, ∑ b, g (vS 1 P.Mbh 0) a b x * Horizon.fallU (vS 1 P.Mbh 0) a x *
        Horizon.fallU (vS 1 P.Mbh 0) b x) = -1))

theorem horizon_chart_hold (P : GravPremises) : HorizonChart P := by
  have hKpos : 0 < Kbh P := by
    have h4 : (0 : ℝ) < 4 := by norm_num
    have hpi : 0 < Real.pi := Real.pi_pos
    have hG : 0 < P.toFullPremises.G := P.toFullPremises.hG
    unfold Kbh
    exact mul_pos (mul_pos h4 hpi) hG
  refine ⟨?_, ?_, ?_⟩
  · intro r0 c hr0 hf0 hunit
    exact Horizon.held_clock_no_regular_extension P.Mbh P.Lam P.Mbh_pos P.Lam_nonneg r0 hr0 hf0 c hunit
  · exact Horizon.held_J_stress_unbounded P.toFullPremises.a0_pos hKpos P.Mbh_pos
  · intro θ hsin
    exact Horizon.pg_chart_through_horizon P.Mbh P.Mbh_pos θ hsin

/-! ## Boundary: the exact negative statements -/

/-- **The boundary**: the held clock with the law on has no cold-term-absent solution unless
    `mu_K = 0` (FPC1 A5 / FPC1BH `no_third_static_option`, at the chart's `K`), and the
    Schwarzschild horizon is exactly `r = 2M` at Lambda = 0.  These are the negative statements the
    certification carries; the positive boundary (the three narrowed rows, the gate card) is in
    `GRAVCERT.md`. -/
def Boundary (P : GravPremises) : Prop :=
  (∀ (f : FPC1A6.Fld) (C μ : ℝ), FPC1BH.Held f C → FPC1BH.LawOn f →
    FPC1BH.ColdAbsent (Kbh P) μ f → μ = 0) ∧
  (∀ r : ℝ, 0 < r → (fS P.Mbh 0 r = 0 ↔ r = 2 * P.Mbh))

theorem boundary_hold (P : GravPremises) : Boundary P := by
  have hKpos : 0 < Kbh P := by
    have h4 : (0 : ℝ) < 4 := by norm_num
    have hpi : 0 < Real.pi := Real.pi_pos
    have hG : 0 < P.toFullPremises.G := P.toFullPremises.hG
    unfold Kbh
    exact mul_pos (mul_pos h4 hpi) hG
  have hK : Kbh P ≠ 0 := hKpos.ne'
  refine ⟨fun f C μ hH hL hc => FPC1BH.no_third_static_option hK (Or.inr hH) hL hc, ?_⟩
  intro r hr
  constructor
  · intro h
    have h' : fS P.Mbh 0 r = 1 - 1 ^ 2 := by rw [h]; norm_num
    simpa using BHS1.sound_horizon_unique P.Mbh 1 r hr.ne' one_ne_zero h'
  · intro h
    rw [h]
    exact Horizon.fS_at_two_M P.Mbh P.Mbh_pos.ne'

/-! ## The master theorem -/

/-- **THE GRAVITY MASTER THEOREM.** From `GravPremises` alone — the explicit P1-P7 premise list,
    the classical anchors (all Lean-proved), and the one cited S18-chart locator (Carroll 4.66,
    carried as premise P7) — the whole gravity sector's consequences follow: FPC1 A16's full chain,
    the S18-chart and its horizon extension, the black-hole observables, the horizon chart (falling
    clock regular; held clock impossible) and the boundary.  CONDITIONAL: true given the premises;
    nothing here derives the premises themselves. -/
theorem gravity_certified (P : GravPremises) :
    PremiseList P ∧ ClassicalAnchors P ∧ BHChart P ∧ BHObservables P ∧ WeakFieldLaw P ∧
      HorizonChart P ∧ Boundary P :=
  ⟨premises_hold P, classical_anchors_hold P, bh_chart_holds P, bh_observables_hold P,
    weak_field_law_holds P, horizon_chart_hold P, boundary_hold P⟩

/-- the master, split for the record: the premise list and the FPC1 A16 chain -/
theorem gravity_certified_full_chain (P : GravPremises) :
    PremiseList P ∧ FPC1Full.BackgroundHolds P.toFullPremises ∧
      FPC1Full.ClockFRWHolds P.toFullPremises ∧ FPC1Full.StaticAll P.toFullPremises ∧
      (∀ E0 : FPC1.EinsteinFRW P.toFullPremises.G P.toFullPremises.H0 P.toFullPremises.X,
        FPC1FS.SeamHolds P.toFullPremises.toStaticPremises E0 P.μc) ∧
      FPC1Full.JeansHolds P.toFullPremises ∧ FPC1Closed.ScopeHolds :=
  ⟨premises_hold P, FPC1Full.full_chain P.toFullPremises⟩

end

end GRAVCERT
