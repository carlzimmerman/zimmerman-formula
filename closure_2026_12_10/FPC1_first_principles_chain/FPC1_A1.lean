import FPC1
import ELV1.Bianchi

/-!
# FPC1 addendum A1 — the cosmology postulates from Einstein's equation on flat FRW, and the whole card

Lane FPC1, addendum A1 (FROZEN_CRITERIA_A1.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED on the gate card;
kappa = 1/2 only from the vacuum postulate. Footings never pooled. The cold component is cold dark energy.

Conventions are ELV1's (`ELV1.FRW`, `ELV1.FRW` Bianchi file): coordinates x = (t, x1, x2, x3), the flat FRW metric
ds^2 = -dt^2 + a(t)^2 dx^2 (so c = 1 in this sector), `Gup a x mu nu` = G^{mu nu} with both indices up, computed from
the metric (`ELV1.FRW.einstein`: G^00 = 3 (a'/a)^2); the perfect fluid `TT a rho p t mu nu` = T^{mu nu}
= (rho + p) u^mu u^nu + p g^{mu nu}. Einstein's equation is `Gup a y mu nu = (8 pi G) * TT a rho p (y 0) mu nu` at
every point y and for every mu, nu.

* A1-T1 `friedmann_of_einstein`: the 00 component of Einstein's equation, read through ELV1's computed Einstein
  tensor, is (a'/a)^2 = (k/3) rho; with k = 8 pi G it is DRV1's P10.
* A1-T2 `EinsteinFRW`, `rhoL_const` (P8 as a theorem), `conserved` (P9's ODE), `toBackground`.
* A1-T3 `EinsteinFRW.consistent` (de Sitter).
* A1-T4 `T8_full_chain`.
* A1-T5 `null_slowness`.
-/

open Filter Topology Real Set

namespace FPC1

open DRV1 ELV1.FRW

/-! ## A1-T1: Friedmann's equation from Einstein's equation -/

/-- A1-T1: on flat FRW (a > 0, a' = da/dt, a'' = da'/dt), if Einstein's equation G^{mu nu} = k T^{mu nu} holds for a
    perfect fluid (ELV1's `Gup` and `TT`), then (a'/a)^2 = (k/3) rho at every time. Only the 00 component is used;
    G^00 = 3 (a'/a)^2 is ELV1's computed Einstein tensor (`ELV1.FRW.einstein`), T^00 = rho (`ELV1.FRW.TT00`). -/
theorem friedmann_of_einstein {a a' a'' ρ p : ℝ → ℝ} (ha : ∀ t, 0 < a t)
    (hda : ∀ t, HasDerivAt a (a' t) t) (hda' : ∀ t, HasDerivAt a' (a'' t) t) {k : ℝ}
    (hE : ∀ y μ ν, Gup a y μ ν = k * TT a ρ p (y 0) μ ν) (t : ℝ) :
    (a' t / a t) ^ 2 = k / 3 * ρ t := by
  have h := hE (fun _ => t) 0 0
  rw [ELV1.FRW.einstein ha hda hda'] at h
  have h00 : TT a ρ p t 0 0 = ρ t := congrFun (TT00 a ρ p) t
  simp only [GT, ite_true] at h
  rw [h00] at h
  have hx := (ha t).ne'
  rw [div_pow]
  field_simp
  field_simp at h
  linarith

/-- A1-T1 with k = 8 pi G: (a'/a)^2 = (8 pi G/3) rho, DRV1's P10 form -/
theorem friedmann_of_einstein_G {a a' a'' ρ p : ℝ → ℝ} (ha : ∀ t, 0 < a t)
    (hda : ∀ t, HasDerivAt a (a' t) t) (hda' : ∀ t, HasDerivAt a' (a'' t) t) {G : ℝ}
    (hE : ∀ y μ ν, Gup a y μ ν = (8 * π * G) * TT a ρ p (y 0) μ ν) (t : ℝ) :
    (a' t / a t) ^ 2 = 8 * π * G / 3 * ρ t := by
  rw [friedmann_of_einstein ha hda hda' hE t]

/-! ## A1-T2: the background as a solution of Einstein's equation -/

/-- A1-T2: A FLAT FRW SOLUTION OF EINSTEIN'S EQUATION with content baryons n, cold dark energy X n (the conserved
    charge at share X; pressureless) and the Lambda component rho_L (pressure -rho_L).

    Why the clock sector puts nothing else into T on FRW: QX17B's identity `DRV1.Cosmo.ac2q_frw_stress_zero` (the
    stiffness stress of the K(Q) clock vanishes on a homogeneous background) is USED AS CITED. The covariant
    derivation of the clock's stress tensor (varying the clock's action with respect to the metric) is NOT in Lean;
    that the clock contributes only the pressureless charge X n on FRW is part of the postulate stated by the field
    `efe` (its right-hand side), not a theorem here.

    Fields that are POSTULATES: `efe` (Einstein's equation with this content: a physics postulate), `matter_conserved`
    (the non-Lambda sector is covariantly conserved on its own, i.e. Lambda exchanges no energy with it; this is what
    ELV1's `lambda_const_of_einstein` needs, and it is the covariant form of DRV1's P9). `a_zero` is a normalisation.
    Everything DRV1's `Background` postulated (P10 Friedmann, P9's ODE, P8 rho_L constant) is then a theorem. -/
structure EinsteinFRW (G H0 X : ℝ) where
  a : ℝ → ℝ
  a' : ℝ → ℝ
  a'' : ℝ → ℝ
  /-- the baryon density -/
  n : ℝ → ℝ
  n' : ℝ → ℝ
  /-- the Lambda density (a function of time a priori; constancy is a theorem) -/
  ρL : ℝ → ℝ
  ρL' : ℝ → ℝ
  G_pos : 0 < G
  X_nonneg : 0 ≤ X
  a_pos : ∀ t, 0 < a t
  da : ∀ t, HasDerivAt a (a' t) t
  da' : ∀ t, HasDerivAt a' (a'' t) t
  dn : ∀ t, HasDerivAt n (n' t) t
  dρL : ∀ t, HasDerivAt ρL (ρL' t) t
  /-- POSTULATE (Einstein's equation on flat FRW, ELV1's form): total density rho_L + (n + X n), total pressure
      -rho_L + 0 -/
  efe : ∀ y μ ν, Gup a y μ ν =
    (8 * π * G) * TT a (fun t => ρL t + (n t + X * n t)) (fun t => -ρL t + 0) (y 0) μ ν
  /-- POSTULATE (separate conservation of the non-Lambda sector; covariant P9) -/
  matter_conserved : ∀ x ν, divT a (fun t => n t + X * n t) (fun _ => 0) x ν = 0
  /-- normalisation a(0) = 1 -/
  a_zero : a 0 = 1

namespace EinsteinFRW

variable {G H0 X : ℝ} (E : EinsteinFRW G H0 X)

theorem dm (t : ℝ) : HasDerivAt (fun t => E.n t + X * E.n t) (E.n' t + X * E.n' t) t :=
  (E.dn t).add ((E.dn t).const_mul X)

/-- A1-T2: P8 AS A THEOREM. rho_L is the same at every time (ELV1's `lambda_const_of_einstein`: Einstein's equation,
    the contracted Bianchi identity of flat FRW, and the separate conservation of the rest) -/
theorem rhoL_const : ∀ t, E.ρL t = E.ρL 0 :=
  lambda_const_of_einstein (ρm := fun t => E.n t + X * E.n t) (pm := fun _ => 0) E.a_pos E.da E.da' E.dρL E.dm
    (by have := E.G_pos; have := Real.pi_pos; positivity) E.efe E.matter_conserved

/-- A1-T2: rho_L has zero derivative at every time -/
theorem rhoL_deriv_zero (t : ℝ) : E.ρL' t = 0 := by
  have hc : E.ρL = fun _ => E.ρL 0 := funext E.rhoL_const
  have h0 : HasDerivAt E.ρL 0 t := by rw [hc]; exact hasDerivAt_const _ _
  exact (E.dρL t).unique h0

/-- A1-T2: P9's ODE as a theorem of the covariant conservation of the non-Lambda sector (ELV1's
    `conservation_iff`, connection computed from the metric): n' = -3 (a'/a) n -/
theorem conserved (t : ℝ) : E.n' t = -3 * (E.a' t / E.a t) * E.n t := by
  have h := (conservation_iff E.a_pos E.da E.dm).mp E.matter_conserved t
  beta_reduce at h
  have hX : 0 < 1 + X := by linarith [E.X_nonneg]
  have h2 : (1 + X) * (E.n' t + 3 * (E.a' t / E.a t) * E.n t) = 0 := by linear_combination h
  rcases mul_eq_zero.1 h2 with h3 | h3
  · linarith
  · linarith

/-- A1-T2: P10 AS A THEOREM. H^2 = (8 pi G/3)(n + X n + rho_L) with H = a'/a -/
theorem friedmann (t : ℝ) : (E.a' t / E.a t) ^ 2 = 8 * π * G / 3 * (E.n t + X * E.n t + E.ρL t) := by
  have h := friedmann_of_einstein_G E.a_pos E.da E.da' E.efe t
  beta_reduce at h
  rw [h]; ring

/-- A1-T2: the constructor. Every field of DRV1's `Background` is proved: `friedmann` (P10) from Einstein's equation,
    `conserved` (P9's ODE) from the covariant conservation of the non-Lambda sector, the constant rho_L (P8) from
    Einstein's equation + Bianchi, `hubble` by definition H = a'/a. -/
noncomputable def toBackground : Background G H0 X where
  a := E.a
  a' := E.a'
  H := fun t => E.a' t / E.a t
  n := E.n
  n' := E.n'
  ρL := E.ρL 0
  a_pos := E.a_pos
  da := E.da
  dn := E.dn
  conserved := E.conserved
  friedmann := fun t => by
    show (E.a' t / E.a t) ^ 2 = 8 * π * G / 3 * (E.n t + X * E.n t + E.ρL 0)
    rw [E.friedmann t, E.rhoL_const t]
  hubble := fun _ => rfl
  a_zero := E.a_zero

/-- a0 = kappa c sqrt(G rho_L(t)) is the same at every time, through ELV1's `a0_const_of_einstein` (DRV1's
    `a0_const` with its premise P8 discharged by Einstein's equation) -/
theorem a0_const (κ c : ℝ) (t : ℝ) : a0tie κ c G (E.ρL t) = a0tie κ c G (E.ρL 0) :=
  a0_const_of_einstein (ρm := fun t => E.n t + X * E.n t) (pm := fun _ => 0) E.a_pos E.da E.da' E.dρL E.dm
    (by have := E.G_pos; have := Real.pi_pos; positivity) E.efe E.matter_conserved κ c G t

/-- the alt footing's density at time t, rho_crit(H(t)) = 3 H(t)^2/(8 pi G), is the TOTAL density n + X n + rho_L
    (so a scale tied to rho_crit(t) would follow the diluting matter; on alt a0 is built on today's H0 only) -/
theorem rhoCrit_total (t : ℝ) :
    rhoCrit G (E.toBackground.H t) = E.n t + X * E.n t + E.ρL 0 := by
  have hG := E.G_pos
  have hpi := Real.pi_pos
  show 3 * (E.a' t / E.a t) ^ 2 / (8 * π * G) = _
  rw [E.friedmann t, E.rhoL_const t]
  field_simp

/-- A1-T3: CONSISTENCY. de Sitter (n = 0, rho_L = rho > 0 constant, a = exp(h t), h^2 = 8 pi G rho/3) satisfies every
    field, Einstein's equation in all sixteen components included -/
theorem consistent {G H0 X ρ : ℝ} (hG : 0 < G) (hX : 0 ≤ X) (hρ : 0 < ρ) : Nonempty (EinsteinFRW G H0 X) := by
  set h := Real.sqrt (8 * π * G / 3 * ρ) with hh
  have hpi := Real.pi_pos
  have hsq : h ^ 2 = 8 * π * G / 3 * ρ := Real.sq_sqrt (by positivity)
  have hda : ∀ t, HasDerivAt (fun t => Real.exp (h * t)) (h * Real.exp (h * t)) t := by
    intro t
    have := ((hasDerivAt_id t).const_mul h).exp
    simpa [mul_comm] using this
  have hda' : ∀ t, HasDerivAt (fun t => h * Real.exp (h * t)) (h * (h * Real.exp (h * t))) t :=
    fun t => (hda t).const_mul h
  have ha : ∀ t, 0 < Real.exp (h * t) := fun t => Real.exp_pos _
  have hm : ∀ t, HasDerivAt (fun t => (fun _ : ℝ => (0 : ℝ)) t + X * (fun _ : ℝ => (0 : ℝ)) t)
      ((fun _ : ℝ => (0 : ℝ)) t + X * (fun _ : ℝ => (0 : ℝ)) t) t :=
    fun t => (hasDerivAt_const t (0 : ℝ)).add ((hasDerivAt_const t (0 : ℝ)).const_mul X)
  refine ⟨{
    a := fun t => Real.exp (h * t)
    a' := fun t => h * Real.exp (h * t)
    a'' := fun t => h * (h * Real.exp (h * t))
    n := fun _ => 0
    n' := fun _ => 0
    ρL := fun _ => ρ
    ρL' := fun _ => 0
    G_pos := hG
    X_nonneg := hX
    a_pos := ha
    da := hda
    da' := hda'
    dn := fun t => hasDerivAt_const t 0
    dρL := fun t => hasDerivAt_const t ρ
    efe := ?_
    matter_conserved := (conservation_iff ha hda hm).mpr (fun t => by simp)
    a_zero := by simp }⟩
  intro y μ ν
  rw [ELV1.FRW.einstein ha hda hda']
  have he := (Real.exp_pos (h * y 0)).ne'
  fin_cases μ <;> fin_cases ν <;> simp [GT, TT, u, giT] <;> field_simp <;> nlinarith [hsq]

end EinsteinFRW

/-! ## A1-T4: the whole card -/

/-- T6's conclusion as a proposition (copied verbatim from `FPC1.T6_chain`, the background left as a parameter) -/
def T6Holds (FP : FirstPrinciples) (S : CapSphere FP.G FP.a0 FP.μq) (B : Background FP.G FP.H0 FP.X) : Prop :=
    (∀ x : ℝ, 0 < x → FP.μq x = muB x) ∧ (∀ s : ℝ, 0 ≤ s → FP.Fq s = F s) ∧
    (∀ r, 0 < r → S.g r = nuB (S.gN r / FP.a0) * S.gN r) ∧
    (∀ r, 0 < r → S.g r ^ 2 / (FP.a0 + S.g r) = S.gN r) ∧
    (∀ r, 0 < r → 0 ≤ S.g r - S.gN r ∧ S.g r - S.gN r ≤ FP.a0) ∧
    (∀ r, 0 < r → S.g r = (nuB (S.gN r / FP.a0) * Real.sqrt (S.gN r / FP.a0)) * Real.sqrt (S.gN r * FP.a0)) ∧
    (∀ M : ℝ, 0 < M → Tendsto (fun r : ℝ => ((FP.G * M / r) * nuB (FP.G * M / (r ^ 2 * FP.a0))) ^ 2) atTop
      (𝓝 (FP.G * M * FP.a0))) ∧
    (∀ r, 0 < r →
      HasDerivAt (fun s => (nuB (FP.G * S.M s / (s ^ 2 * FP.a0)) - 1) * S.M s)
        (4 * π * r ^ 2 * rhoPh FP.G FP.a0 r (S.ρ r) (FP.G * S.M r / (r ^ 2 * FP.a0))) r ∧
      0 ≤ rhoPh FP.G FP.a0 r (S.ρ r) (FP.G * S.M r / (r ^ 2 * FP.a0))) ∧
    ClosedValue FP.footing FP.a0 FP.c FP.H0 FP.ΩΛ ∧ (5.7888 < Zfoot ∧ Zfoot < 5.7889) ∧
    (∀ t, B.n t = B.n 0 / B.a t ^ 3) ∧
    (∀ t, B.H t ^ 2 / FP.H0 ^ 2 =
      (1 + FP.X) * (B.n 0 / rhoCrit FP.G FP.H0) / B.a t ^ 3 + B.ρL / rhoCrit FP.G FP.H0) ∧
    (∀ r gN : ℝ, r < FP.Lstar → FP.screen.field FP.a0 r gN = gN) ∧
    (∀ r gN : ℝ, FP.Lstar ≤ r → FP.screen.field FP.a0 r gN = nuB (gN / FP.a0) * gN)

/-- POSTULATE P12 (no slip, Phi = Psi): the lensing potential's radial derivative equals the dynamical field -/
def P12NoSlip (g dΦ : ℝ → ℝ) : Prop := ∀ r, 0 < r → dΦ r = g r

/-- POSTULATE P15 (rule 5, counted once): a hot system's total mass is its baryons plus X times its baryons -/
def P15CountedOnce (X Mb Mtot : ℝ) : Prop := Mtot = Mb + X * Mb

/-- POSTULATE P13 (the clock's map onto the aether couplings): c1 = K_B, c3 = -K_B, c4 = c14 - K_B. The
    Foster-Jacobson formulas behind `alpha1FJ`, `alpha2FJ` and c_T^2 = 1/(1 - c13) are literature (P-aether), NOT
    FORMALIZED -/
def P13ClockMap (c1 c3 c4 KB c14 : ℝ) : Prop := c1 = KB ∧ c3 = -KB ∧ c4 = c14 - KB

/-- A1-T4: THE WHOLE CARD. From the first principles, one static spherical system with an AQUAL response, and a flat
    FRW solution of Einstein's equation (same G, H0, X), with P12, P13, P15 and P16 as named hypotheses:
    (T6) everything in `T6_chain`, the background now BUILT from Einstein's equation (`toBackground`);
    (E) P10 Friedmann and P8 rho_L constant as theorems;
    (L) lensing: with P12 the lensing acceleration is the law's g;
    (R5) rule 5 (P15): M_tot = (1 + X) M_b and baryon fraction 100/641;
    (R6) rule 6 (P16): every joint (with H0 matched) joins at R_3, is continuous there, is monotone, counts the cold
      mass once on both branches, and has v* falling as H grows;
    (A0) a0 constant in time: the canonical tie on rho_L is the same at every time, and equals the principles' a0 at
      every time once rho_L(0) is identified with Omega_L rho_crit(H0); on alt, the density rho_crit(H(t)) is the
      total density (a0 is built on today's H0);
    (P13) the solar-system rows under the clock's map. -/
theorem T8_full_chain (FP : FirstPrinciples) (S : CapSphere FP.G FP.a0 FP.μq) (E : EinsteinFRW FP.G FP.H0 FP.X)
    (dΦ : ℝ → ℝ) (hP12 : P12NoSlip S.g dΦ) :
    -- (T6)
    T6Holds FP S E.toBackground ∧
    -- (E)
    (∀ t, (E.a' t / E.a t) ^ 2 = 8 * π * FP.G / 3 * (E.n t + FP.X * E.n t + E.ρL t)) ∧
    (∀ t, E.ρL' t = 0 ∧ E.ρL t = E.ρL 0) ∧
    -- (L)
    (∀ r, 0 < r → (dΦ r + S.g r) / 2 = nuB (S.gN r / FP.a0) * S.gN r) ∧
    -- (R5)
    (∀ Mb Mtot : ℝ, 0 < Mb → P15CountedOnce FP.X Mb Mtot →
      Mtot = (1 + FP.X) * Mb ∧ Mb / Mtot = 1 / (1 + FP.X) ∧ Mb / Mtot = 100 / 641) ∧
    -- (R6)
    (∀ J : P16Joint, J.H0 = FP.H0 → ∀ (Mb : ℝ) (Mph : ℝ → ℝ),
      J.outer (FP.X * Mb) Mph J.R3 = Mph J.R3 ∧
      (ContinuousAt Mph J.R3 →
        ContinuousAt (fun r => if r ≤ J.R3 then Mph r else J.outer (FP.X * Mb) Mph r) J.R3) ∧
      (Monotone Mph → Mph J.R3 ≤ FP.X * Mb →
        Monotone (fun r => if r ≤ J.R3 then Mph r else J.outer (FP.X * Mb) Mph r)) ∧
      Tendsto (J.outer (FP.X * Mb) Mph) atTop (𝓝 (FP.X * Mb)) ∧
      Tendsto (fun r => FP.X * Mb * J.S r) atTop (𝓝 (FP.X * Mb)) ∧
      (0 < J.vstar0 → ∀ z1 z2 : ℝ, 0 < J.Hz z1 → J.Hz z1 ≤ J.Hz z2 → J.vstar z2 ≤ J.vstar z1)) ∧
    -- (A0)
    (∀ t, a0tie (1 / 2) FP.c FP.G (E.ρL t) = a0tie (1 / 2) FP.c FP.G (E.ρL 0)) ∧
    (FP.footing = Footing.canonical → E.ρL 0 = FP.ΩΛ * rhoCrit FP.G FP.H0 →
      ∀ t, FP.a0 = a0tie (1 / 2) FP.c FP.G (E.ρL t)) ∧
    (∀ t, rhoCrit FP.G (E.toBackground.H t) = E.n t + FP.X * E.n t + E.ρL 0) ∧
    -- (P13)
    (∀ c1 c3 c4 KB c14 : ℝ, P13ClockMap c1 c3 c4 KB c14 → KB ≠ 0 → alpha1FJ c1 c3 c4 = -4 * c14) ∧
    (∀ c1 c2 c3 c4 KB c14 : ℝ, P13ClockMap c1 c3 c4 KB c14 → KB ≠ 0 → c2 ≠ 0 → 2 - c14 ≠ 0 →
      alpha2FJ c1 c2 c3 c4 = alpha2closed c14 c2) ∧
    (∀ c1 c3 c4 KB c14 : ℝ, P13ClockMap c1 c3 c4 KB c14 → 1 / (1 - (c1 + c3)) = 1) := by
  refine ⟨T6_chain FP S E.toBackground, E.friedmann, fun t => ⟨E.rhoL_deriv_zero t, E.rhoL_const t⟩,
    fun r hr => ?_, fun Mb Mtot hMb hP => ?_, fun J hJ Mb Mph => ?_,
    E.a0_const (1 / 2) FP.c, fun hf h0 t => ?_, E.rhoCrit_total, ?_, ?_, ?_⟩
  · exact (S.toStatic FP.a0_pos FP.mu_forced).lensing FP.hG FP.a0_pos hr (hP12 r hr)
  · have h1 := counted_once hMb FP.X_nonneg
    have h2 := (FP.toFormB).hot_baryon_fraction hMb
    unfold P15CountedOnce at hP; subst hP
    exact ⟨h1.1, h1.2, h2⟩
  · refine ⟨J.join _ Mph, J.continuous_at_R3 _ Mph, J.monotone_slow _ Mph, J.total_slow _ Mph,
      J.total_fast _, fun hv z1 z2 h1 h12 => J.vstar_falls hv (by rw [hJ]; exact FP.hH0) h1 h12⟩
  · rw [FP.a0_eq, hf]
    simp only [FormB.a0, FirstPrinciples.toFormB]
    rw [E.rhoL_const t, h0]
  · rintro c1 c3 c4 KB c14 ⟨h1, h3, h4⟩ hK; rw [h1, h3, h4]; exact alpha1_clock KB c14 hK
  · rintro c1 c2 c3 c4 KB c14 ⟨h1, h3, h4⟩ hK hc2 h2; rw [h1, h3, h4]; exact alpha2_clock KB c14 c2 hK hc2 h2
  · rintro c1 c3 c4 KB c14 ⟨h1, h3, h4⟩; rw [h1, h3]; exact cT_clock KB

/-- A1-T4 premises are satisfiable on each footing: a FirstPrinciples (placeholder numbers, not data) with a CapSphere
    and a flat FRW solution of Einstein's equation (de Sitter); P12 holds with dPhi := g -/
theorem T8_consistent (f : Footing) :
    ∃ FP : FirstPrinciples, FP.footing = f ∧ Nonempty (CapSphere FP.G FP.a0 FP.μq) ∧
      Nonempty (EinsteinFRW FP.G FP.H0 FP.X) ∧ ∀ S : CapSphere FP.G FP.a0 FP.μq, P12NoSlip S.g S.g := by
  obtain ⟨FP, hf, hS, _⟩ := T6_consistent f
  exact ⟨FP, hf, hS, EinsteinFRW.consistent FP.hG (by rw [FP.X_measured]; norm_num) one_pos,
    fun S _ _ => rfl⟩

/-! ## A1-T5: the weak-field null condition (algebra behind "light bends by grad(Phi + Psi)") -/

/-- A1-T5: for ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2, a null ray has coordinate speed |dx/dt| = 1/n with
    n = sqrt((1 - 2 Psi)/(1 + 2 Phi)). For |Phi|, |Psi| <= 1/4 the slowness is 1 - (Phi + Psi) up to an explicit
    quadratic remainder: |n - (1 - (Phi + Psi))| <= 20 (Phi^2 + Psi^2). (DRV1.Lensing writes the metric with the
    names of Phi and Psi swapped; the sum Phi + Psi is the same.) Fermat's principle (rays extremise the optical
    path int n dl, so they bend by grad n = -grad(Phi + Psi) at first order) is a named literature step, NOT
    FORMALIZED. -/
theorem null_slowness {Φ Ψ : ℝ} (hΦ : |Φ| ≤ 1 / 4) (hΨ : |Ψ| ≤ 1 / 4) :
    |Real.sqrt ((1 - 2 * Ψ) / (1 + 2 * Φ)) - (1 - (Φ + Ψ))| ≤ 20 * (Φ ^ 2 + Ψ ^ 2) := by
  rw [abs_le] at hΦ hΨ
  obtain ⟨hΦ1, hΦ2⟩ := hΦ
  obtain ⟨hΨ1, hΨ2⟩ := hΨ
  have hd : 0 < 1 + 2 * Φ := by linarith
  have hq : 0 ≤ (1 - 2 * Ψ) / (1 + 2 * Φ) := div_nonneg (by linarith) hd.le
  set n := Real.sqrt ((1 - 2 * Ψ) / (1 + 2 * Φ)) with hn
  have hn0 : 0 ≤ n := Real.sqrt_nonneg _
  have hn2 : n ^ 2 * (1 + 2 * Φ) = 1 - 2 * Ψ := by
    rw [hn, Real.sq_sqrt hq]; field_simp
  set m := 1 - (Φ + Ψ) with hm
  have hm2 : 1 / 2 ≤ m := by rw [hm]; linarith
  set R := (Φ + Ψ) * (3 * Φ - Ψ - 2 * Φ * (Φ + Ψ)) with hR
  have key : (n - m) * ((n + m) * (1 + 2 * Φ)) = R := by
    have e : (n - m) * ((n + m) * (1 + 2 * Φ)) = n ^ 2 * (1 + 2 * Φ) - m ^ 2 * (1 + 2 * Φ) := by ring
    rw [e, hn2, hm, hR]; ring
  have hRu : R ≤ 5 * (Φ ^ 2 + Ψ ^ 2) := by
    rw [hR]
    nlinarith [mul_nonneg (by linarith : (0 : ℝ) ≤ Φ + 1 / 4) (sq_nonneg (Φ + Ψ)), sq_nonneg (Φ - Ψ),
      sq_nonneg Ψ, sq_nonneg (Φ + Ψ)]
  have hRl : -(5 * (Φ ^ 2 + Ψ ^ 2)) ≤ R := by
    rw [hR]
    nlinarith [mul_nonneg (by linarith : (0 : ℝ) ≤ 1 / 4 - Φ) (sq_nonneg (Φ + Ψ)), sq_nonneg (Φ + Ψ),
      sq_nonneg (Φ + 3 * Ψ), sq_nonneg Φ, sq_nonneg Ψ]
  have hP : 1 / 4 ≤ (n + m) * (1 + 2 * Φ) := by nlinarith
  have hPpos : 0 < (n + m) * (1 + 2 * Φ) := by linarith
  have habs : |n - m| * ((n + m) * (1 + 2 * Φ)) = |R| := by
    rw [← key, abs_mul, abs_of_pos hPpos]
  have hRa : |R| ≤ 5 * (Φ ^ 2 + Ψ ^ 2) := abs_le.2 ⟨hRl, hRu⟩
  nlinarith [abs_nonneg (n - m)]

end FPC1

#print axioms FPC1.friedmann_of_einstein
#print axioms FPC1.friedmann_of_einstein_G
#print axioms FPC1.EinsteinFRW.dm
#print axioms FPC1.EinsteinFRW.rhoL_const
#print axioms FPC1.EinsteinFRW.rhoL_deriv_zero
#print axioms FPC1.EinsteinFRW.conserved
#print axioms FPC1.EinsteinFRW.friedmann
#print axioms FPC1.EinsteinFRW.toBackground
#print axioms FPC1.EinsteinFRW.a0_const
#print axioms FPC1.EinsteinFRW.rhoCrit_total
#print axioms FPC1.EinsteinFRW.consistent
#print axioms FPC1.T8_full_chain
#print axioms FPC1.T8_consistent
#print axioms FPC1.null_slowness
