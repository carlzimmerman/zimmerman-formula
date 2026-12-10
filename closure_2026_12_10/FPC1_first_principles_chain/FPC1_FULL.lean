import FPC1_FS
import FPC1_A13
import FPC1_A14
import FPC1_A12

/-!
# FPC1 addendum A16 ("FULL") — one master theorem with the background on an interval

Lane FPC1 (criteria `FROZEN_CRITERIA_FULL.md`). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED; kappa = 1/2 here is a consequence of the vacuum postulate,
which is equivalent to it (`FPC1.T4_iff`). Footings never pooled. The cold component is cold dark energy.

A7's master `closed_chain` carries a global background that only a universe without positive matter density meets
(A13 `no_global_matter`). Here ONE premise structure `FullPremises` carries:

* the static sector of A15 (`extends FPC1FS.StaticPremises`);
* the background on an open preconnected time set I containing 0 (A13), with Einstein's equation whose non-Lambda
  content is the baryons B0/a^3 plus the clock's conserved charge X B0/a^3 (A10 / A14);
* the clock on the background: A10's reduced Lagrangian N a^3 f(tau'/N) with the record's f = mu^2 (Q - 1)^2/(2K),
  K = 4 pi G, its tau equation on I, and the share as an initial condition at t = 0.

* U2 `background` (CONSTRUCTED, not a field) and `BackgroundHolds`; U3 `ClockFRWHolds`; U4 `StaticAll`,
  `full_chain_bh`; U5 the seam at the background's own stiffness; U6 `JeansHolds`; U7 `full_chain`,
  `full_extends_closed`; U8 `fullWitness`, `full_consistent`, `full_chain_nonvacuous` (with matter, X = 5.41 > 0,
  an explicit clock).

EINSTEIN'S EQUATION IS TAKEN WITH THE CLOCK'S STIFF REMAINDER DROPPED: its right-hand side is the dust content
B0/a^3 + X B0/a^3; the exact content from the reduced action differs from it by K (X B0)^2/(2 mu^2)/a^6 in density and
in pressure (`ClockFRWHolds`, last conjunct). The reduction of the covariant action to the reduced Lagrangian, the
1+1 weak-field Lagrangian of A6 / A12 and the static Lagrangian of A5 are CITED.
-/

open Filter Topology Real Set

namespace FPC1Full

open DRV1 FPC1 FPC1Closed FPC1FS

/-! ## U1: the premises -/

/-- **THE FULL PREMISES** (ledger types in `FULL_CHAIN.md`). The static premises of A15 plus, on the time set I: the
    scale factor and the Lambda density, the baryons with their conservation, the clock with its stiffness and its
    reduced-action equation, the share as an initial condition, and Einstein's equation. No `EinsteinFRW` /
    `EinsteinFRWOn` field, no conservation field of the non-Lambda sector, no matter density other than `nb`. -/
structure FullPremises extends FPC1FS.StaticPremises where
  /-- EXISTENCE / REGULARITY: the time set -/
  I : Set ℝ
  I_open : IsOpen I
  I_conn : IsPreconnected I
  zero_mem : (0 : ℝ) ∈ I
  /-- EXISTENCE / REGULARITY: the scale factor, its derivatives, the Lambda density and its derivative -/
  a : ℝ → ℝ
  a' : ℝ → ℝ
  a'' : ℝ → ℝ
  ρL : ℝ → ℝ
  ρL' : ℝ → ℝ
  a_pos : ∀ t ∈ I, 0 < a t
  da : ∀ t ∈ I, HasDerivAt a (a' t) t
  da' : ∀ t ∈ I, HasDerivAt a' (a'' t) t
  dρL : ∀ t ∈ I, HasDerivAt ρL (ρL' t) t
  /-- EXISTENCE / REGULARITY (normalisation) -/
  a_zero : a 0 = 1
  /-- MEASURED: the baryon content per comoving volume -/
  B0 : ℝ
  B0_pos : 0 < B0
  /-- EXISTENCE / REGULARITY: the baryon density -/
  nb : ℝ → ℝ
  /-- PRINCIPLE (baryon conservation on I) -/
  baryons : ∀ t ∈ I, nb t * a t ^ 3 = B0
  /-- EXISTENCE / REGULARITY: the clock on the background, its rate and the rate's derivative -/
  tau : ℝ → ℝ
  v : ℝ → ℝ
  v' : ℝ → ℝ
  dtau : ∀ t ∈ I, HasDerivAt tau (v t) t
  dv : ∀ t ∈ I, HasDerivAt v (v' t) t
  /-- PRINCIPLE (parameter of the clock's action): the background's stiffness -/
  μc : ℝ
  μc_pos : 0 < μc
  /-- PRINCIPLE (the clock's equation of the reduced action, A10's `ELtau`, record's f, K = 4 pi G) -/
  clock_eq : ∀ t ∈ I, FPC1A10.ELtau (FPC1A10.Lred (FPC1A10.fq μc (4 * π * G))) a tau t = 0
  /-- MEASURED (initial condition): the clock's charge today is X times the baryons' -/
  share0 : a 0 ^ 3 * FPC1A10.nF (FPC1A10.fq μc (4 * π * G)) a tau 0 = X * B0
  /-- PRINCIPLE (Einstein's equation on flat FRW, ELV1's form, at every point of the slab y 0 ∈ I; content
      rho_L + baryons + the clock's charge, pressure -rho_L; the clock's stiff remainder DROPPED) -/
  efe : ∀ y : ELV1.FRW.Pt, y 0 ∈ I → ∀ μ ν, ELV1.FRW.Gup a y μ ν = (8 * π * G) *
    ELV1.FRW.TT a (fun t => ρL t + (B0 / a t ^ 3 + X * (B0 / a t ^ 3))) (fun t => -ρL t + 0) (y 0) μ ν

/-- K = 4 pi G > 0 -/
theorem K_pos (F : FullPremises) : 0 < 4 * π * F.G := by
  have := F.hG; have := Real.pi_pos; positivity

/-- the background's cold term (A10's `fq`) and the static seam's (A11's `fq`) are one function -/
theorem fq_same : FPC1A10.fq = FPC1A11.fq := by
  funext μ K q; rfl

/-! ## U2: the background, constructed -/

/-- **U2**: the interval background BUILT from the premises: n := B0/a^3, its derivative and the conservation of the
    non-Lambda sector are theorems (A14 `dust_hasDeriv_at`, `dust_conserved_I`), not fields -/
noncomputable def background (F : FullPremises) : FPC1A13.EinsteinFRWOn F.I F.G F.H0 F.X where
  a := F.a
  a' := F.a'
  a'' := F.a''
  n := fun t => F.B0 / F.a t ^ 3
  n' := fun t => -3 * (F.a' t / F.a t) * (F.B0 / F.a t ^ 3)
  ρL := F.ρL
  ρL' := F.ρL'
  G_pos := F.hG
  X_nonneg := F.X_nonneg
  I_open := F.I_open
  I_conn := F.I_conn
  zero_mem := F.zero_mem
  a_pos := F.a_pos
  da := F.da
  da' := F.da'
  dn := fun t ht => FPC1A14.dust_hasDeriv_at (F.a_pos t ht) (F.da t ht) F.B0
  dρL := F.dρL
  efe := F.efe
  matter_conserved := FPC1A14.dust_conserved_I F.a_pos F.da F.B0 F.X
  a_zero := F.a_zero

/-- U2: A13's background block on I for the constructed background -/
def BackgroundHolds (F : FullPremises) : Prop :=
  FPC1A13.T8BackgroundOn F.toFirstPrinciples (background F)

theorem background_holds (F : FullPremises) : BackgroundHolds F :=
  FPC1A13.T8_background_on F.toFirstPrinciples (background F)

/-! ## U3: the clock on the background -/

/-- **U3**, K = 4 pi G, f = the record's quadratic at the background's stiffness. On I: (i) the baryon density is
    B0/a^3 and is the background's matter density; (ii) the clock's charge a^3 n = X B0 (conserved; its value is the
    initial condition `share0`); (iii) the clock's charge density over the baryon density is X (constant in time
    because of the action; its VALUE is the measured X through the initial condition, not derived); (iv) continuity
    of the clock's energy and pressure; (v) baryons plus the clock's full content (stiff part kept) are covariantly
    conserved; (vi) the clock's energy and pressure are dust plus the stiff part; (vii) the exact content minus the
    dust content used in Einstein's equation is K (X B0)^2/(2 mu^2)/a^6 in density and in pressure. EINSTEIN'S
    EQUATION (`FullPremises.efe`) IS TAKEN WITH THIS STIFF REMAINDER DROPPED. -/
def ClockFRWHolds (F : FullPremises) : Prop :=
  (∀ t ∈ F.I, F.nb t = F.B0 / F.a t ^ 3 ∧ (background F).n t = F.nb t) ∧
  (∀ t ∈ F.I, F.a t ^ 3 * FPC1A10.nF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t = F.X * F.B0) ∧
  (∀ t ∈ F.I, FPC1A10.nF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t / F.nb t = F.X) ∧
  (∀ t ∈ F.I, HasDerivAt (FPC1A10.epsF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau)
    (-(3 * (F.a' t / F.a t)) * (FPC1A10.epsF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t +
      FPC1A10.pF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t)) t) ∧
  (∀ x : ELV1.FRW.Pt, x 0 ∈ F.I → ∀ ν, ELV1.FRW.divT F.a
    (fun t => F.nb t + FPC1A10.epsF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t)
    (fun t => FPC1A10.pF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t) x ν = 0) ∧
  (∀ t ∈ F.I, FPC1A10.epsF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t =
      F.X * F.B0 / F.a t ^ 3 + 4 * π * F.G * (F.X * F.B0) ^ 2 / (2 * F.μc ^ 2 * F.a t ^ 6) ∧
    FPC1A10.pF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t =
      4 * π * F.G * (F.X * F.B0) ^ 2 / (2 * F.μc ^ 2 * F.a t ^ 6)) ∧
  (∀ t ∈ F.I,
    F.ρL t + (F.nb t + FPC1A10.epsF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t) =
      F.ρL t + (F.B0 / F.a t ^ 3 + F.X * (F.B0 / F.a t ^ 3)) +
        4 * π * F.G * (F.X * F.B0) ^ 2 / (2 * F.μc ^ 2) / F.a t ^ 6 ∧
    -F.ρL t + FPC1A10.pF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t =
      (-F.ρL t + 0) + 4 * π * F.G * (F.X * F.B0) ^ 2 / (2 * F.μc ^ 2) / F.a t ^ 6)

/-- the charge a^3 n = X B0 at every t ∈ I (A14 `charge_const_I` + the initial condition) -/
theorem charge_eq (F : FullPremises) {t : ℝ} (ht : t ∈ F.I) :
    F.a t ^ 3 * FPC1A10.nF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t = F.X * F.B0 := by
  rw [FPC1A14.charge_const_I (FPC1A10.fq_hasDeriv F.μc _) (FPC1A10.fq'_hasDeriv F.μc _) F.I_open F.a_pos F.da
    F.dtau F.dv F.I_conn F.clock_eq ht F.zero_mem]
  exact F.share0

theorem clock_frw_holds (F : FullPremises) : ClockFRWHolds F := by
  have hK := K_pos F
  have hB := F.B0_pos.ne'
  have hc : ∀ t ∈ F.I, F.a t ^ 3 * FPC1A10.nF (FPC1A10.fq F.μc (4 * π * F.G)) F.a F.tau t = F.X * F.B0 :=
    fun t ht => charge_eq F ht
  have hXB : F.X * F.B0 / F.B0 = F.X := mul_div_cancel_right₀ F.X hB
  refine ⟨fun t ht => ?_, hc, fun t ht => ?_, fun t ht => ?_, ?_, fun t ht => ?_, fun t ht => ?_⟩
  · have hat := (F.a_pos t ht).ne'
    have e : F.nb t = F.B0 / F.a t ^ 3 := by field_simp; linarith [F.baryons t ht]
    exact ⟨e, e.symm⟩
  · rw [FPC1A14.share_const_I F.a_pos F.B0_pos F.baryons hc ht, hXB]
  · exact FPC1A14.continuity_I (FPC1A10.fq_hasDeriv F.μc _) (FPC1A10.fq'_hasDeriv F.μc _) F.I_open F.a_pos F.da
      F.dtau F.dv ht (F.clock_eq t ht)
  · exact FPC1A14.clock_conserved_full_I F.I_open F.a_pos F.da F.dtau F.dv F.clock_eq F.baryons
  · exact ⟨FPC1A14.quad_eps_scaling_I F.μc_pos hK F.I_open F.a_pos F.da F.dtau F.dv ht (hc t ht),
      FPC1A14.quad_p_scaling_I F.μc_pos hK F.I_open F.a_pos F.da F.dtau F.dv ht (hc t ht)⟩
  · have h := FPC1A14.exact_content_remainder_I (ρL := F.ρL) F.μc_pos hK F.I_open F.a_pos F.da F.dtau F.dv
      F.B0_pos F.baryons hc ht
    rw [hXB] at h
    exact h

/-! ## U4: the static sector (A15) -/

/-- **U4**: for every background slot E0 of A15's carrier: the static conclusion, the constructed sphere, the
    held-clock class -/
def StaticAll (F : FullPremises) : Prop :=
  ∀ E0 : EinsteinFRW F.G F.H0 F.X, StaticHolds (carrier F.toStaticPremises E0) ∧
    SphereHolds F.toStaticPremises E0 ∧ HeldClassHolds F.toStaticPremises E0

theorem static_all (F : FullPremises) : StaticAll F := fun E0 =>
  ⟨static_chain F.toStaticPremises E0, sphere_holds F.toStaticPremises E0, held_class_holds F.toStaticPremises E0⟩

/-- **U4 (black holes)**: for every slot E0 and any black-hole premises B over the carrier, A8's `BHHolds` -/
theorem full_chain_bh (F : FullPremises) (E0 : EinsteinFRW F.G F.H0 F.X)
    (B : FPC1BH.BHPremises (carrier F.toStaticPremises E0)) :
    StaticHolds (carrier F.toStaticPremises E0) ∧ FPC1BH.BHHolds (carrier F.toStaticPremises E0) B :=
  static_chain_bh F.toStaticPremises E0 B

/-! ## U5: the seam at the background's own stiffness -/

/-- **U5, THE ONE-STIFFNESS SEAM AT THE BACKGROUND'S STIFFNESS.** The background's cold sector exists only with
    mu_c > 0 (its charge X B0 > 0 needs f' != 0); the static sector holds at stiffness 0 (rule 6, through A9's `Aof`);
    on a held clock they cannot be one constant: at mu_c the held-clock density is non-zero somewhere in every shell
    of the constructed sphere (A15 `one_stiffness_seam`, with the same f by `fq_same`). Rule 6 is an input; this is
    the one-stiffness problem, STATED, NOT SOLVED. -/
theorem seam_holds (F : FullPremises) (E0 : EinsteinFRW F.G F.H0 F.X) :
    SeamHolds F.toStaticPremises E0 F.μc :=
  one_stiffness_seam F.toStaticPremises E0 F.μc F.μc_pos

/-! ## U6: the Jeans relation at K = 4 pi G and mu = mu_c -/

section Jeans

open FPC1A6 FPC1A12

/-- **U6**: A12's `jeans_derived` at K = 4 pi G, mu = mu_c (every other symbol quantified with A12's own
    hypotheses), `rate_half_at_mu` and `jeans_locked` at the same K and mu. Linear 1+1 weak-field response in A6's
    regime only (A12's scope). -/
def JeansHolds (F : FullPremises) : Prop :=
  (∀ chi0 : ℝ → ℝ → ℝ, Sm chi0 → (∀ t x, dx (dx chi0) t x = 0) →
    ∀ st sq c P0 rhob k : ℝ, st ^ 2 = 1 → (sq = 1 ∨ sq = -1) →
      0 < N0bg st (4 * π * F.G) F.μc c P0 → rhob = -N0bg st (4 * π * F.G) F.μc c P0 → k ≠ 0 →
    (∀ t x, resC st sq (4 * π * F.G) F.μc (pert st c P0 rhob 0 0 (fun _ _ => 0) (fun _ _ => 0) chi0) t x = 0
        ∧ resP st sq (4 * π * F.G) F.μc (pert st c P0 rhob 0 0 (fun _ _ => 0) (fun _ _ => 0) chi0) t x = 0) ∧
    ((∃ γ A1 A2 B1 B2 : ℝ, γ ≠ 0 ∧ ¬(A1 = 0 ∧ A2 = 0 ∧ B1 = 0 ∧ B2 = 0) ∧
        ∀ t x, deriv (fun eps => resC st sq (4 * π * F.G) F.μc
            (pert st c P0 rhob 0 eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0
          ∧ deriv (fun eps => resP st sq (4 * π * F.G) F.μc
            (pert st c P0 rhob 0 eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0)
      ↔ sq = 1) ∧
    ((∃ w A1 A2 B1 B2 : ℝ, ¬(A1 = 0 ∧ A2 = 0 ∧ B1 = 0 ∧ B2 = 0) ∧
        ∀ t x, deriv (fun eps => resC st sq (4 * π * F.G) F.μc
            (pert st c P0 rhob 0 eps (wv k w A1 A2) (wv k w B1 B2) chi0) t x) 0 = 0
          ∧ deriv (fun eps => resP st sq (4 * π * F.G) F.μc
            (pert st c P0 rhob 0 eps (wv k w A1 A2) (wv k w B1 B2) chi0) t x) 0 = 0)
      ↔ sq = -1)) ∧
  (∀ N0 k W2 W0 : ℝ, 0 < N0 →
    W2 * (k ^ 2 + F.μc ^ 2) = -(1 * 1 * (4 * π * F.G) * N0 * F.μc ^ 2) →
    W0 * (0 ^ 2 + F.μc ^ 2) = -(1 * 1 * (4 * π * F.G) * N0 * F.μc ^ 2) →
    W2 < 0 ∧ W0 = -((4 * π * F.G) * N0) ∧ (W2 = W0 / 2 ↔ k ^ 2 = F.μc ^ 2)) ∧
  (∀ chi0 : ℝ → ℝ → ℝ, Sm chi0 → (∀ t x, dx (dx chi0) t x = 0) →
    ∀ st c P0 rhob k : ℝ, st ^ 2 = 1 → 0 < N0bg st (4 * π * F.G) F.μc c P0 → k ≠ 0 → k ^ 2 ≠ F.μc ^ 2 →
    ((∃ γ A1 A2 B1 B2 : ℝ, γ ≠ 0 ∧ ¬(A1 = 0 ∧ A2 = 0 ∧ B1 = 0 ∧ B2 = 0) ∧
        ∀ t x, deriv (fun eps => resC st 1 (4 * π * F.G) F.μc
            (pert st c P0 rhob 1 eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0
          ∧ deriv (fun eps => resP st 1 (4 * π * F.G) F.μc
            (pert st c P0 rhob 1 eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0)
      ↔ k ^ 2 < F.μc ^ 2))

theorem jeans_holds (F : FullPremises) : JeansHolds F := by
  have hK := K_pos F
  have hμ := F.μc_pos.ne'
  refine ⟨fun chi0 hc hchi st sq c P0 rhob k hst hsq hN hsub hk => ?_,
    fun N0 k W2 W0 hN h h0 => rate_half_at_mu _ _ N0 k W2 W0 hK hμ hN h h0,
    fun chi0 hc hchi st c P0 rhob k hst hN hk hkμ => jeans_locked hc hchi st _ _ c P0 rhob k hst hK hμ hN hk hkμ⟩
  exact jeans_derived hc hchi st sq _ _ c P0 rhob k hst hsq hK hμ hN hsub hk

end Jeans

/-! ## U7: the master theorem -/

/-- **U7, THE FULL CHAIN.** From `FullPremises` alone: the background block on I for the constructed background, the
    clock on it (charge, share = X, continuity, conservation, the stiff remainder Einstein's equation drops), the
    static sector of A15 for every background slot, the one-stiffness seam at the background's stiffness for every
    slot, the Jeans relation at K = 4 pi G and mu = mu_c, and A7's scope block (joint witness, the not-derived
    statements). CONDITIONAL: true given the premises. -/
theorem full_chain (F : FullPremises) :
    BackgroundHolds F ∧ ClockFRWHolds F ∧ StaticAll F ∧
      (∀ E0 : EinsteinFRW F.G F.H0 F.X, SeamHolds F.toStaticPremises E0 F.μc) ∧ JeansHolds F ∧ ScopeHolds :=
  ⟨background_holds F, clock_frw_holds F, static_all F, seam_holds F, jeans_holds F, scope_holds⟩

/-- **U7 (nothing lost)**: every `ClosedPremises` still gives A7's whole conclusion split as A15's static part and
    the background part (A15 `closed_iff_static_background` applied to A7's `closed_chain`) -/
theorem full_extends_closed (P : ClosedPremises) : StaticHolds P ∧ T8Background P :=
  (closed_iff_static_background P).1 (closed_chain P)

/-- U7: the static conclusion of every `ClosedPremises` (A15 `static_of_closed`) -/
theorem full_static_of_closed (P : ClosedPremises) : StaticHolds P :=
  static_of_closed P (closed_chain P)

/-! ## U8: a witness with matter and an explicit clock -/

section Witness

open FPC1A13

/-- c0 = K N0 rho/(mu^2 M), N0 = X m, K = 4 pi G, M = (1 + X) m -/
noncomputable def c0w (G X ρ m μ : ℝ) : ℝ := 4 * π * G * (X * m) * ρ / (μ ^ 2 * Mw X m)
/-- the clock's rate v = 1 + c0/sinh^2(beta (t - tb)) -/
noncomputable def vw (G X ρ m μ : ℝ) (t : ℝ) : ℝ := 1 + c0w G X ρ m μ / Sw G X ρ m t ^ 2
/-- dv/dt = -2 c0 beta cosh/sinh^3 -/
noncomputable def vw' (G X ρ m μ : ℝ) (t : ℝ) : ℝ :=
  -(2 * c0w G X ρ m μ * (Kw G X ρ m t * βw G ρ)) / Sw G X ρ m t ^ 3
/-- the clock tau = t - (c0/beta) cosh/sinh(beta (t - tb)) -/
noncomputable def tauw (G X ρ m μ : ℝ) (t : ℝ) : ℝ := t - c0w G X ρ m μ / βw G ρ * (Kw G X ρ m t / Sw G X ρ m t)

variable {G X ρ m μ : ℝ} (hG : 0 < G) (hX : 0 ≤ X) (hρ : 0 < ρ) (hm : 0 < m) (hμ : 0 < μ)

include hG hρ in
theorem hasDerivAt_vw {t : ℝ} (ht : tbw G X ρ m < t) : HasDerivAt (vw G X ρ m μ) (vw' G X ρ m μ t) t := by
  have hS := (Sw_pos hG hρ ht).ne'
  have h := ((hasDerivAt_const t (c0w G X ρ m μ)).div ((hasDerivAt_Sw t).pow 2) (pow_ne_zero 2 hS)).const_add 1
  refine h.congr_deriv ?_
  unfold vw'
  simp only [Pi.pow_apply]
  field_simp
  ring

include hG hρ in
theorem hasDerivAt_tauw {t : ℝ} (ht : tbw G X ρ m < t) : HasDerivAt (tauw G X ρ m μ) (vw G X ρ m μ t) t := by
  have hS := (Sw_pos hG hρ ht).ne'
  have hb := (βw_pos hG hρ).ne'
  have h := (hasDerivAt_id t).sub (((hasDerivAt_Kw (G := G) (X := X) (ρ := ρ) (m := m) t).div (hasDerivAt_Sw t) hS).const_mul
    (c0w G X ρ m μ / βw G ρ))
  refine h.congr_deriv ?_
  have hK := Kw_sq (G := G) (X := X) (ρ := ρ) (m := m) t
  unfold vw
  field_simp
  linear_combination c0w G X ρ m μ * hK

include hG hX hρ hm hμ in
/-- the clock's charge on the witness: a^3 f'(v) = X m for t > tb -/
theorem charge_w {t : ℝ} (ht : tbw G X ρ m < t) :
    aw G X ρ m t ^ 3 * FPC1A10.fq' μ (4 * π * G) (vw G X ρ m μ t) = X * m := by
  have hS := (Sw_pos hG hρ ht).ne'
  have hM := (Mw_pos hX hm).ne'
  have hK : (4 * π * G) ≠ 0 := by have := Real.pi_pos; positivity
  rw [aw_cube hX hρ hm]
  unfold FPC1A10.fq' vw c0w
  field_simp
  ring

include hG hX hρ hm hμ in
/-- the clock equation of the reduced action holds on (tb, inf) for the witness -/
theorem clock_eq_w {t : ℝ} (ht : t ∈ Ioi (tbw G X ρ m)) :
    FPC1A10.ELtau (FPC1A10.Lred (FPC1A10.fq μ (4 * π * G))) (aw G X ρ m) (tauw G X ρ m μ) t = 0 := by
  rw [FPC1A14.EL_tau_eq_I (FPC1A10.fq_hasDeriv μ _) (FPC1A10.fq'_hasDeriv μ _) isOpen_Ioi
    (fun _ hs => aw_pos hG hX hρ hm hs) (fun _ hs => hasDerivAt_aw hG hX hρ hm hs)
    (fun _ hs => hasDerivAt_tauw hG hρ hs) (fun _ hs => hasDerivAt_vw hG hρ hs) ht]
  have e : (fun s => aw G X ρ m s ^ 3 * FPC1A10.fq' μ (4 * π * G) (vw G X ρ m μ s)) =ᶠ[𝓝 t] fun _ => X * m := by
    filter_upwards [isOpen_Ioi.mem_nhds ht] with s hs
    exact charge_w hG hX hρ hm hμ hs
  rw [e.deriv_eq, deriv_const, neg_zero]

/-- **U8**: the full premises on the static premises SP with A13's dust + Lambda background on (tb, inf)
    (Lambda density rho, baryons m/a^3, B0 = m), the explicit clock (`tauw`, `vw`) at stiffness mu, the share
    X = SP's measured X (5.41 > 0); Einstein's equation is A13's `witness` field -/
noncomputable def fullWitness (SP : StaticPremises) {ρ m μ : ℝ} (hρ : 0 < ρ) (hm : 0 < m) (hμ : 0 < μ) :
    FullPremises where
  toStaticPremises := SP
  I := Ioi (tbw SP.G SP.X ρ m)
  I_open := isOpen_Ioi
  I_conn := isPreconnected_Ioi
  zero_mem := tbw_neg SP.hG SP.X_nonneg hρ hm
  a := aw SP.G SP.X ρ m
  a' := aw' SP.G SP.X ρ m
  a'' := aw'' SP.G SP.X ρ m
  ρL := fun _ => ρ
  ρL' := fun _ => 0
  a_pos := fun _ ht => aw_pos SP.hG SP.X_nonneg hρ hm ht
  da := fun _ ht => hasDerivAt_aw SP.hG SP.X_nonneg hρ hm ht
  da' := fun _ ht => hasDerivAt_aw' SP.hG SP.X_nonneg hρ hm ht
  dρL := fun t _ => hasDerivAt_const t ρ
  a_zero := aw_zero SP.hG SP.X_nonneg hρ hm
  B0 := m
  B0_pos := hm
  nb := nw SP.G SP.X ρ m
  baryons := fun t ht => by
    have := (aw_pos SP.hG SP.X_nonneg hρ hm ht).ne'
    unfold nw; field_simp
  tau := tauw SP.G SP.X ρ m μ
  v := vw SP.G SP.X ρ m μ
  v' := vw' SP.G SP.X ρ m μ
  dtau := fun _ ht => hasDerivAt_tauw SP.hG hρ ht
  dv := fun _ ht => hasDerivAt_vw SP.hG hρ ht
  μc := μ
  μc_pos := hμ
  clock_eq := fun _ ht => clock_eq_w SP.hG SP.X_nonneg hρ hm hμ ht
  share0 := by
    have h0 : (0 : ℝ) ∈ Ioi (tbw SP.G SP.X ρ m) := tbw_neg SP.hG SP.X_nonneg hρ hm
    rw [FPC1A14.nF_eq_I (FPC1A10.fq_hasDeriv μ _) (FPC1A10.fq'_hasDeriv μ _) isOpen_Ioi
      (fun _ hs => aw_pos SP.hG SP.X_nonneg hρ hm hs) (fun _ hs => hasDerivAt_aw SP.hG SP.X_nonneg hρ hm hs)
      (fun _ hs => hasDerivAt_tauw SP.hG hρ hs) (fun _ hs => hasDerivAt_vw SP.hG hρ hs) h0]
    exact charge_w SP.hG SP.X_nonneg hρ hm hμ h0
  efe := (witness SP.hG SP.X_nonneg hρ hm SP.H0).efe

/-- U8: the witness's fields, named: I = (tb, inf) with tb < 0, a^3 = (M/rho) sinh^2(beta (t - tb)), B0 = m,
    nb = m/a^3 > 0, rho_L = rho, the clock's rate 1 + c0/sinh^2(beta (t - tb)), c0 = K X m rho/(mu^2 M), and its
    charge a^3 n = X m > 0 -/
theorem fullWitness_fields (SP : StaticPremises) {ρ m μ : ℝ} (hρ : 0 < ρ) (hm : 0 < m) (hμ : 0 < μ) :
    (fullWitness SP hρ hm hμ).I = Ioi (tbw SP.G SP.X ρ m) ∧ tbw SP.G SP.X ρ m < 0 ∧
    (∀ t ∈ (fullWitness SP hρ hm hμ).I, (fullWitness SP hρ hm hμ).a t ^ 3 =
      Mw SP.X m / ρ * Real.sinh (βw SP.G ρ * (t - tbw SP.G SP.X ρ m)) ^ 2) ∧
    (fullWitness SP hρ hm hμ).B0 = m ∧
    (∀ t ∈ (fullWitness SP hρ hm hμ).I, 0 < (fullWitness SP hρ hm hμ).nb t) ∧
    (fullWitness SP hρ hm hμ).ρL = (fun _ => ρ) ∧
    (∀ t, (fullWitness SP hρ hm hμ).v t =
      1 + c0w SP.G SP.X ρ m μ / Real.sinh (βw SP.G ρ * (t - tbw SP.G SP.X ρ m)) ^ 2) ∧
    c0w SP.G SP.X ρ m μ = 4 * π * SP.G * (SP.X * m) * ρ / (μ ^ 2 * Mw SP.X m) ∧
    0 < SP.X * m := by
  refine ⟨rfl, tbw_neg SP.hG SP.X_nonneg hρ hm, fun t _ => aw_cube SP.X_nonneg hρ hm t, rfl, fun t ht => ?_, rfl,
    fun t => rfl, rfl, ?_⟩
  · have := aw_pos SP.hG SP.X_nonneg hρ hm ht
    show 0 < m / aw SP.G SP.X ρ m t ^ 3
    positivity
  · rw [SP.X_measured]; positivity

end Witness

/-- **U8, A WITNESS WITH MATTER, PER FOOTING.** On each footing there are full premises with positive baryon content,
    the measured share X = 5.41 > 0 and the time set (tb, inf), tb < 0 (A15's static witness, A13's dust + Lambda
    background with rho = m = 1, the explicit clock at mu_c = 1; placeholder numbers, not data) -/
theorem full_consistent (f : Footing) :
    ∃ F : FullPremises, F.footing = f ∧ 0 < F.B0 ∧ 0 < F.X ∧ ∃ tb : ℝ, tb < 0 ∧ F.I = Ioi tb := by
  obtain ⟨SP, hf⟩ := static_consistent f
  refine ⟨fullWitness SP one_pos one_pos one_pos, hf, one_pos, ?_, _,
    FPC1A13.tbw_neg SP.hG SP.X_nonneg one_pos one_pos, rfl⟩
  show 0 < SP.X
  rw [SP.X_measured]; norm_num

/-- **U8 with the master**: on each footing, full premises with matter for which the whole conclusion of
    `full_chain` holds, and for every slot E0 the black-hole block with A8's witness hole -/
theorem full_chain_nonvacuous (f : Footing) :
    ∃ F : FullPremises, F.footing = f ∧ 0 < F.B0 ∧ 0 < F.X ∧ (∃ tb : ℝ, tb < 0 ∧ F.I = Ioi tb) ∧
      (BackgroundHolds F ∧ ClockFRWHolds F ∧ StaticAll F ∧
        (∀ E0 : EinsteinFRW F.G F.H0 F.X, SeamHolds F.toStaticPremises E0 F.μc) ∧ JeansHolds F ∧ ScopeHolds) ∧
      ∀ E0 : EinsteinFRW F.G F.H0 F.X, StaticHolds (carrier F.toStaticPremises E0) ∧
        FPC1BH.BHHolds (carrier F.toStaticPremises E0) (FPC1BH.bhWitness (carrier F.toStaticPremises E0)) := by
  obtain ⟨F, hf, hB, hX, htb⟩ := full_consistent f
  exact ⟨F, hf, hB, hX, htb, full_chain F, fun E0 => full_chain_bh F E0 _⟩

end FPC1Full

#print FPC1Full.FullPremises
#print FPC1FS.StaticPremises
#print FPC1.FirstPrinciples
#print FPC1.Core

#print axioms FPC1Full.FullPremises
#print axioms FPC1Full.K_pos
#print axioms FPC1Full.fq_same
#print axioms FPC1Full.background
#print axioms FPC1Full.BackgroundHolds
#print axioms FPC1Full.background_holds
#print axioms FPC1Full.ClockFRWHolds
#print axioms FPC1Full.charge_eq
#print axioms FPC1Full.clock_frw_holds
#print axioms FPC1Full.StaticAll
#print axioms FPC1Full.static_all
#print axioms FPC1Full.full_chain_bh
#print axioms FPC1Full.seam_holds
#print axioms FPC1Full.JeansHolds
#print axioms FPC1Full.jeans_holds
#print axioms FPC1Full.full_chain
#print axioms FPC1Full.full_extends_closed
#print axioms FPC1Full.full_static_of_closed
#print axioms FPC1Full.c0w
#print axioms FPC1Full.vw
#print axioms FPC1Full.vw'
#print axioms FPC1Full.tauw
#print axioms FPC1Full.hasDerivAt_vw
#print axioms FPC1Full.hasDerivAt_tauw
#print axioms FPC1Full.charge_w
#print axioms FPC1Full.clock_eq_w
#print axioms FPC1Full.fullWitness
#print axioms FPC1Full.fullWitness_fields
#print axioms FPC1Full.full_consistent
#print axioms FPC1Full.full_chain_nonvacuous
