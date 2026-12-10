import FPC1_FULL
/-! FPC1 A16 (FULL) MUTATE twin U-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

U-M1: `FullPremises` WITHOUT the baryon-conservation field `baryons`. The background is still built exactly as in
`FPC1_FULL.lean` (it compiles: its matter density is B0/a^3 from Einstein's equation's content). The planted claim:
the background's matter density is the baryon density nb on I, proved as `clock_frw_holds` proves it; without
`baryons` it must fail (nb is an arbitrary function). -/

open Filter Topology Real Set

namespace FPC1FullM1

open DRV1 FPC1 FPC1Closed FPC1FS

structure FullPremisesM1 extends FPC1FS.StaticPremises where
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


noncomputable def backgroundM1 (F : FullPremisesM1) : FPC1A13.EinsteinFRWOn F.I F.G F.H0 F.X where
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

/-- the planted claim: without baryon conservation, the background's matter is still the baryon density -/
theorem U_M1_matter_is_baryons (F : FullPremisesM1) : ∀ t ∈ F.I, (backgroundM1 F).n t = F.nb t := by
  intro t ht
  have hat := (F.a_pos t ht).ne'
  show F.B0 / F.a t ^ 3 = F.nb t
  field_simp
  linarith

end FPC1FullM1
