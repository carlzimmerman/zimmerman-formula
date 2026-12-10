import FPC1
import ELV1.Radial
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Exp

/-!
# FPC1 addendum A5 — P7 -> P1: action (A)'s static sector and the AQUAL equation with mu = x/(1+x)

Lane FPC1, addendum A5 (criteria FROZEN_CRITERIA_A5.md). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* are untouched and stay FITTED. This link uses no footing (no
pooling). The cold component is cold dark energy.

CITED, NOT FORMALISED HERE: the reduction from the covariant action (A) (QX17 RESULT.md section 0; the carrier v3s) to
the static weak-field density (JOINTS J3, sympy residual 0; conventions Q = 1/N, N = 1 + Phi, c = 1, K = 4 pi G)

    L_static(Phi, p) = -(a0^2/K) Fj(p^2/a0^2) - Lambda/(2K) + mu_K^2 (Phi + C)^2/(2K) - rho Phi,
    Fj(X) = (1/2)[X - 2 sqrt X + 2 ln(1 + sqrt X)] = DRV1.F / 2,

with C = 0 in J3 (C = the background offset of HLT1 / FBR1's -mu_K^2 (phi + C)/K). The Lean STARTS at L_static.

* L1 `Fj_eq_half_F`, `Fj_hasDeriv` (tied to FPC1 `F_hasDeriv_muB`), `Lgrad_hasDeriv`: the gradient part has
  derivative -(1/K) muB(|p|/a0) p at EVERY real p (through ELV1 `Lrad_hasDeriv`); branches p > 0, p < 0.
* L2 `ELplanar`, `ELsph`: the Euler-Lagrange expression built from Mathlib `deriv` of L_static in Phi and in p
  (never defined as the target). `ELplanar_eq`, `ELplanar_iff`: EL = 0 iff d/dx[muB(|Phi'|/a0) Phi'] +
  mu_K^2 (Phi + C) = K rho (both branches at once); `aqual_flux_deriv_pos`: explicit form on Phi' > 0.
  `ELsph_eq`, `ELsph_iff`: the spherical version with the r^2 measure. The sign of the mass term is + (Helmholtz).
* L3 `L3_law`: mu_K = 0 + spherical data (DRV1's matter and regularity) => g_N = muB(g/a0) g = g^2/(a0 + g) and the
  cap identity 0 < g - g_N, 1/(g - g_N) = 1/g + 1/a0 (FPC1 `T1_cap_iff_law`) at every r > 0.
* L4 `L4_half_gap`, `L4_term`; certified SI instances `L4_P9`, `L4_BBN` (lower bounds) and `L4_KiDS` (upper bound).
* L5 `ActionStatic`, `ColdTermAbsent`, `SphData`; `L5_link`; `L5_aqual_iff_cold`; `L5_cold_iff_muK_zero`;
  `L5_P16_not_enough` (P16Joint's fields do not give the condition); `L5_consistent`; `L5_converse`.
-/

open Filter Topology Real Set

namespace FPC1A5

open DRV1 FPC1

/-! ## L1: the action's F and its derivative -/

/-- J3's Fj(X) = (1/2)[X - 2 sqrt X + 2 ln(1 + sqrt X)] (the action's static gradient function) -/
noncomputable def Fj (s : ℝ) : ℝ := (1 / 2) * (s - 2 * Real.sqrt s + 2 * Real.log (1 + Real.sqrt s))

/-- L1: Fj = F/2, with F = DRV1.F = FPC1's F -/
theorem Fj_eq_half_F (s : ℝ) : Fj s = F s / 2 := by unfold Fj F; ring

/-- L1: Fj'(s) = muB(sqrt s)/2 for s > 0 (from FPC1 `F_hasDeriv_muB`) -/
theorem Fj_hasDeriv {s : ℝ} (hs : 0 < s) : HasDerivAt Fj (muB (Real.sqrt s) / 2) s := by
  have h := (F_hasDeriv_muB hs).div_const 2
  have e : (fun t => F t / 2) = Fj := by funext t; rw [Fj_eq_half_F]
  rwa [e] at h

/-- the gradient part of L_static, -(a0^2/K) Fj(p^2/a0^2) -/
noncomputable def Lgrad (a0 K p : ℝ) : ℝ := -(a0 ^ 2 / K) * Fj (p ^ 2 / a0 ^ 2)

/-- the gradient part is minus ELV1's radial density at G = K/(4 pi) -/
theorem Lgrad_eq_neg_Lrad {a0 K : ℝ} (hK : 0 < K) (p : ℝ) :
    Lgrad a0 K p = -ELV1.Lrad (K / (4 * π)) a0 p := by
  unfold Lgrad ELV1.Lrad
  rw [Fj_eq_half_F]
  have hpi := Real.pi_pos
  field_simp
  ring

/-- L1: d/dp of the gradient part is -(1/K) muB(|p|/a0) p at every real p -/
theorem Lgrad_hasDeriv {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (p : ℝ) :
    HasDerivAt (Lgrad a0 K) (-(1 / K) * (muB (|p| / a0) * p)) p := by
  have hG : 0 < K / (4 * π) := by positivity
  have h := (ELV1.Lrad_hasDeriv hG ha p).neg
  have e : (-ELV1.Lrad (K / (4 * π)) a0) = Lgrad a0 K := by
    funext q; rw [Pi.neg_apply, Lgrad_eq_neg_Lrad hK]
  rw [e] at h
  refine h.congr_deriv ?_
  unfold ELV1.Lrad' muB
  have hpi := Real.pi_pos
  have h1 : 0 < a0 + |p| := by positivity
  field_simp

/-- L1, branch p > 0: -(1/K) muB(p/a0) p -/
theorem Lgrad_hasDeriv_pos {a0 K p : ℝ} (ha : 0 < a0) (hK : 0 < K) (hp : 0 < p) :
    HasDerivAt (Lgrad a0 K) (-(1 / K) * (muB (p / a0) * p)) p := by
  have h := Lgrad_hasDeriv ha hK p; rwa [abs_of_pos hp] at h

/-- L1, mirrored branch p < 0: -(1/K) muB(-p/a0) p -/
theorem Lgrad_hasDeriv_neg {a0 K p : ℝ} (ha : 0 < a0) (hK : 0 < K) (hp : p < 0) :
    HasDerivAt (Lgrad a0 K) (-(1 / K) * (muB (-p / a0) * p)) p := by
  have h := Lgrad_hasDeriv ha hK p; rwa [abs_of_neg hp] at h

/-! ## L2: the Euler-Lagrange equation, derived from L_static -/

/-- J3's static density L_static(Phi, p), with the background offset C (C = 0 is J3's) -/
noncomputable def Ldens (a0 K μK C Λ ρ φ p : ℝ) : ℝ :=
  Lgrad a0 K p - Λ / (2 * K) + μK ^ 2 * (φ + C) ^ 2 / (2 * K) - ρ * φ

/-- dL/dPhi by HasDerivAt -/
theorem Ldens_dphi (a0 K μK C Λ ρ p φ : ℝ) :
    HasDerivAt (fun f => Ldens a0 K μK C Λ ρ f p) (μK ^ 2 * (φ + C) / K - ρ) φ := by
  have e : (fun f => Ldens a0 K μK C Λ ρ f p)
      = fun f => (Lgrad a0 K p - Λ / (2 * K)) + (μK ^ 2 * (f + C) ^ 2 / (2 * K) - ρ * f) := by
    funext f; simp only [Ldens]; ring
  rw [e]
  have h1 : HasDerivAt (fun f => (f + C) ^ 2) (2 * (φ + C)) φ :=
    (((hasDerivAt_id' φ).add_const C).pow 2).congr_deriv (by push_cast; ring)
  have h2 : HasDerivAt (fun f => μK ^ 2 * (f + C) ^ 2 / (2 * K) - ρ * f)
      (μK ^ 2 * (2 * (φ + C)) / (2 * K) - ρ * 1) φ :=
    ((h1.const_mul (μK ^ 2)).div_const (2 * K)).sub ((hasDerivAt_id' φ).const_mul ρ)
  exact (h2.const_add (Lgrad a0 K p - Λ / (2 * K))).congr_deriv (by ring)

/-- dL/dp by HasDerivAt -/
theorem Ldens_dp {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (μK C Λ ρ φ p : ℝ) :
    HasDerivAt (fun q => Ldens a0 K μK C Λ ρ φ q) (-(1 / K) * (muB (|p| / a0) * p)) p := by
  have e : (fun q => Ldens a0 K μK C Λ ρ φ q)
      = fun q => Lgrad a0 K q + (-(Λ / (2 * K)) + μK ^ 2 * (φ + C) ^ 2 / (2 * K) - ρ * φ) := by
    funext q; simp only [Ldens]; ring
  rw [e]
  exact (Lgrad_hasDeriv ha hK p).add_const _

/-- the planar (1-D) Euler-Lagrange expression dL/dPhi - d/dx (dL/dp), from Mathlib `deriv` -/
noncomputable def ELplanar (a0 K μK C Λ : ℝ) (ρ φ : ℝ → ℝ) (x : ℝ) : ℝ :=
  deriv (fun f => Ldens a0 K μK C Λ (ρ x) f (deriv φ x)) (φ x)
    - deriv (fun y => deriv (fun q => Ldens a0 K μK C Λ (ρ y) (φ y) q) (deriv φ y)) x

/-- L2: the computed EL, (1/K)(d/dx[muB(|Phi'|/a0) Phi'] + mu_K^2 (Phi + C) - K rho), for every Phi -/
theorem ELplanar_eq {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (μK C Λ : ℝ) (ρ φ : ℝ → ℝ) (x : ℝ) :
    ELplanar a0 K μK C Λ ρ φ x =
      (1 / K) * (deriv (fun y => muB (|deriv φ y| / a0) * deriv φ y) x + μK ^ 2 * (φ x + C) - K * ρ x) := by
  unfold ELplanar
  rw [(Ldens_dphi a0 K μK C Λ (ρ x) (deriv φ x) (φ x)).deriv]
  have e : (fun y => deriv (fun q => Ldens a0 K μK C Λ (ρ y) (φ y) q) (deriv φ y))
      = fun y => -(1 / K) * (muB (|deriv φ y| / a0) * deriv φ y) := by
    funext y; exact (Ldens_dp ha hK μK C Λ (ρ y) (φ y) (deriv φ y)).deriv
  rw [e, deriv_const_mul_field']
  field_simp
  ring

/-- L2 (planar): EL = 0 iff d/dx[muB(|Phi'|/a0) Phi'] + mu_K^2 (Phi + C) = K rho (both branches) -/
theorem ELplanar_iff {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (μK C Λ : ℝ) (ρ φ : ℝ → ℝ) (x : ℝ) :
    ELplanar a0 K μK C Λ ρ φ x = 0 ↔
      deriv (fun y => muB (|deriv φ y| / a0) * deriv φ y) x + μK ^ 2 * (φ x + C) = K * ρ x := by
  rw [ELplanar_eq ha hK]
  constructor
  · intro h
    have := (mul_eq_zero.1 h).resolve_left (by positivity)
    linarith
  · intro h; rw [show deriv (fun y => muB (|deriv φ y| / a0) * deriv φ y) x + μK ^ 2 * (φ x + C) - K * ρ x = 0
      by linarith]; ring

/-- L2, branch Phi' > 0, explicit: with Phi' = phi1 everywhere, phi1' = phi2 at x and phi1 x > 0,
    d/dx[muB(|phi1|/a0) phi1] = phi1 (2 a0 + phi1)/(a0 + phi1)^2 * phi2 -/
theorem aqual_flux_deriv_pos {a0 : ℝ} (ha : 0 < a0) {φ1 : ℝ → ℝ} {x φ2 : ℝ}
    (h1 : HasDerivAt φ1 φ2 x) (hpos : 0 < φ1 x) :
    HasDerivAt (fun y => muB (|φ1 y| / a0) * φ1 y)
      (φ1 x * (2 * a0 + φ1 x) / (a0 + φ1 x) ^ 2 * φ2) x := by
  have hev : ∀ᶠ y in 𝓝 x, 0 < φ1 y := h1.continuousAt.eventually (lt_mem_nhds hpos)
  have hq : HasDerivAt (fun y => φ1 y ^ 2 / (a0 + φ1 y))
      ((2 * φ1 x * φ2 * (a0 + φ1 x) - φ1 x ^ 2 * φ2) / (a0 + φ1 x) ^ 2) x := by
    have := (h1.pow 2).div (h1.const_add a0) (by positivity)
    exact this.congr_deriv (by rw [Pi.pow_apply]; push_cast; ring)
  refine (hq.congr_deriv ?_).congr_of_eventuallyEq ?_
  · have : (a0 + φ1 x) ≠ 0 := by positivity
    field_simp; ring
  · filter_upwards [hev] with y hy
    unfold muB; rw [abs_of_pos hy]
    have : 0 < a0 + φ1 y := by positivity
    field_simp

/-- the spherical Euler-Lagrange expression with the r^2 measure, from Mathlib `deriv` -/
noncomputable def ELsph (a0 K μK C Λ : ℝ) (ρ φ : ℝ → ℝ) (r : ℝ) : ℝ :=
  deriv (fun f => r ^ 2 * Ldens a0 K μK C Λ (ρ r) f (deriv φ r)) (φ r)
    - deriv (fun s => deriv (fun q => s ^ 2 * Ldens a0 K μK C Λ (ρ s) (φ s) q) (deriv φ s)) r

/-- L2 (spherical): the computed EL -/
theorem ELsph_eq {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (μK C Λ : ℝ) (ρ φ : ℝ → ℝ) (r : ℝ) :
    ELsph a0 K μK C Λ ρ φ r =
      (1 / K) * (deriv (fun s => s ^ 2 * (muB (|deriv φ s| / a0) * deriv φ s)) r
        + r ^ 2 * (μK ^ 2 * (φ r + C)) - K * (r ^ 2 * ρ r)) := by
  unfold ELsph
  rw [((Ldens_dphi a0 K μK C Λ (ρ r) (deriv φ r) (φ r)).const_mul (r ^ 2)).deriv]
  have e : (fun s => deriv (fun q => s ^ 2 * Ldens a0 K μK C Λ (ρ s) (φ s) q) (deriv φ s))
      = fun s => -(1 / K) * (s ^ 2 * (muB (|deriv φ s| / a0) * deriv φ s)) := by
    funext s
    rw [((Ldens_dp ha hK μK C Λ (ρ s) (φ s) (deriv φ s)).const_mul (s ^ 2)).deriv]
    ring
  rw [e, deriv_const_mul_field']
  field_simp
  ring

/-- L2 (spherical): EL = 0 iff d/dr[r^2 muB(|Phi'|/a0) Phi'] + r^2 mu_K^2 (Phi + C) = K r^2 rho -/
theorem ELsph_iff {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (μK C Λ : ℝ) (ρ φ : ℝ → ℝ) (r : ℝ) :
    ELsph a0 K μK C Λ ρ φ r = 0 ↔
      deriv (fun s => s ^ 2 * (muB (|deriv φ s| / a0) * deriv φ s)) r + r ^ 2 * (μK ^ 2 * (φ r + C))
        = K * (r ^ 2 * ρ r) := by
  rw [ELsph_eq ha hK]
  constructor
  · intro h
    have := (mul_eq_zero.1 h).resolve_left (by positivity)
    linarith
  · intro h
    rw [show deriv (fun s => s ^ 2 * (muB (|deriv φ s| / a0) * deriv φ s)) r + r ^ 2 * (μK ^ 2 * (φ r + C))
      - K * (r ^ 2 * ρ r) = 0 by linarith]; ring

/-! ## L3: the law and the cap from the action's static sector with the cold term absent -/

/-- the spherical AQUAL equation with muB (r^2 measure) -/
def AQUALsph (a0 K : ℝ) (ρ φ : ℝ → ℝ) (r : ℝ) : Prop :=
  deriv (fun s => s ^ 2 * (muB (|deriv φ s| / a0) * deriv φ s)) r = K * (r ^ 2 * ρ r)

/-- core: AQUAL on r > 0 + DRV1's matter and regularity => the law (three forms) and the cap identity -/
theorem law_of_aqual {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) {φ ρ M gN : ℝ → ℝ}
    (hA : ∀ r, 0 < r → AQUALsph a0 K ρ φ r)
    (hg : ∀ r, 0 < r → 0 < deriv φ r)
    (hgd : ∀ r, 0 < r → DifferentiableAt ℝ (deriv φ) r)
    (hN : ∀ r, r ≠ 0 → gN r = K / (4 * π) * M r / r ^ 2)
    (hM : ∀ r, 0 < r → HasDerivAt M (4 * π * r ^ 2 * ρ r) r)
    (hreg : Tendsto (fun r => r ^ 2 * (muB (deriv φ r / a0) * deriv φ r - gN r)) (𝓝[>] 0) (𝓝 0)) :
    ∀ r, 0 < r → gN r = muB (deriv φ r / a0) * deriv φ r ∧ gN r = deriv φ r ^ 2 / (a0 + deriv φ r) ∧
      (0 < deriv φ r - gN r ∧ 1 / (deriv φ r - gN r) = 1 / deriv φ r + 1 / a0) := by
  have hEL : ∀ r, 0 < r → HasDerivAt (fun s => s ^ 2 * (muB (deriv φ s / a0) * deriv φ s))
      (K / (4 * π) * (4 * π * r ^ 2 * ρ r)) r := by
    intro r hr
    have hne : (1 : ℝ) + deriv φ r / a0 ≠ 0 := by have := hg r hr; positivity
    have hdiff : DifferentiableAt ℝ (fun s => s ^ 2 * (muB (deriv φ s / a0) * deriv φ s)) r := by
      unfold muB
      exact (differentiableAt_id.pow 2).mul
        ((((hgd r hr).div_const a0).div (((hgd r hr).div_const a0).const_add 1) hne).mul (hgd r hr))
    have heq : (fun s => s ^ 2 * (muB (deriv φ s / a0) * deriv φ s)) =ᶠ[𝓝 r]
        (fun s => s ^ 2 * (muB (|deriv φ s| / a0) * deriv φ s)) := by
      filter_upwards [Ioi_mem_nhds hr] with s hs
      rw [abs_of_pos (hg s hs)]
    have hd := hdiff.hasDerivAt
    rw [heq.deriv_eq, hA r hr] at hd
    refine hd.congr_deriv ?_
    have hpi := Real.pi_pos
    field_simp
  have hlaw := spherical_law_rule4 ha hEL hN hM hreg hg
  intro r hr
  have h4 := hlaw r hr
  have hgr := hg r hr
  have hmu : muB (deriv φ r / a0) * deriv φ r = deriv φ r ^ 2 / (a0 + deriv φ r) := by
    unfold muB; have : 0 < a0 + deriv φ r := by positivity
    field_simp
  refine ⟨by rw [hmu, h4], h4.symm, (T1_cap_iff_law hgr ha).2 h4.symm⟩

/-- L3: with mu_K = 0, the action's spherical EL (=0 on r > 0), Phi' > 0 and differentiable on r > 0, the enclosed
    mass M' = 4 pi r^2 rho, g_N = G M/r^2 with G = K/(4 pi), and DRV1's regularity at the centre: the law
    g_N = muB(g/a0) g = g^2/(a0 + g) and the cap identity hold at every r > 0. -/
theorem L3_law {a0 K C Λ : ℝ} (ha : 0 < a0) (hK : 0 < K) {φ ρ M gN : ℝ → ℝ}
    (hEL : ∀ r, 0 < r → ELsph a0 K 0 C Λ ρ φ r = 0)
    (hg : ∀ r, 0 < r → 0 < deriv φ r)
    (hgd : ∀ r, 0 < r → DifferentiableAt ℝ (deriv φ) r)
    (hN : ∀ r, r ≠ 0 → gN r = K / (4 * π) * M r / r ^ 2)
    (hM : ∀ r, 0 < r → HasDerivAt M (4 * π * r ^ 2 * ρ r) r)
    (hreg : Tendsto (fun r => r ^ 2 * (muB (deriv φ r / a0) * deriv φ r - gN r)) (𝓝[>] 0) (𝓝 0)) :
    ∀ r, 0 < r → gN r = muB (deriv φ r / a0) * deriv φ r ∧ gN r = deriv φ r ^ 2 / (a0 + deriv φ r) ∧
      (0 < deriv φ r - gN r ∧ 1 / (deriv φ r - gN r) = 1 / deriv φ r + 1 / a0) := by
  refine law_of_aqual ha hK (fun r hr => ?_) hg hgd hN hM hreg
  have h := (ELsph_iff ha hK 0 C Λ ρ φ r).1 (hEL r hr)
  unfold AQUALsph; simpa using h

/-! ## L4: the cold term cannot be made small over a range where Phi changes -/

/-- L4: for every C, one of the two values |Phi1 + C|, |Phi2 + C| is at least |Phi1 - Phi2|/2 -/
theorem L4_half_gap (a b C : ℝ) : |a - b| / 2 ≤ max |a + C| |b + C| := by
  have h1 : |a - b| ≤ |a + C| + |b + C| := by
    calc |a - b| = |(a + C) - (b + C)| := by ring_nf
      _ ≤ |a + C| + |b + C| := abs_sub _ _
  have := le_max_left |a + C| |b + C|
  have := le_max_right |a + C| |b + C|
  linarith

/-- L4: the term mu_K^2 |Phi + C| reaches mu_K^2 |DeltaPhi|/2 at one of the two radii -/
theorem L4_term (μK a b C : ℝ) : μK ^ 2 * |a - b| / 2 ≤ max (μK ^ 2 * |a + C|) (μK ^ 2 * |b + C|) := by
  rw [← mul_max_of_nonneg _ _ (sq_nonneg μK), mul_div_assoc]
  exact mul_le_mul_of_nonneg_left (L4_half_gap a b C) (sq_nonneg μK)

/-- L4: with mu_K = 0 the term vanishes for every Phi and C -/
theorem L4_zero (a C : ℝ) : (0 : ℝ) ^ 2 * (a + C) = 0 := by ring

-- SI inputs (fpc1_a5_si.py), named:
/-- G, CODATA 2018 [m^3 kg^-1 s^-2] -/
noncomputable def Gsi : ℝ := 6.6743e-11
/-- c, exact [m/s] -/
noncomputable def csi : ℝ := 299792458
/-- parsec, IAU 2015 [m] -/
noncomputable def pcsi : ℝ := 3.0856775814913673e16
/-- megaparsec [m] -/
noncomputable def Mpcsi : ℝ := 3.0856775814913673e22
/-- solar mass, IAU 2015 nominal [kg] -/
noncomputable def Msun : ℝ := 1.98841e30
/-- flat rotation speed, 220 km/s [m/s]; DeltaPhi_N = v^2 over one e-fold of radius (Phi_N = v^2 ln r) -/
noncomputable def vsi : ℝ := 220000
/-- baryon density 0.1 Msun/pc^3 [kg/m^3] -/
noncomputable def rhob : ℝ := 0.1 * Msun / pcsi ^ 3
/-- the law's operator 4 pi G rho_b / c^2 [m^-2] -/
noncomputable def opLaw : ℝ := 4 * π * Gsi * rhob / csi ^ 2
/-- the cold term's lower bound mu_K^2 (v/c)^2 / 2 [m^-2], mu_K in m^-1 -/
noncomputable def coldLB (μK : ℝ) : ℝ := μK ^ 2 * (vsi / csi) ^ 2 / 2
/-- mu_K = 1e9 per Mpc (FBR1's adopted point P9) [m^-1] -/
noncomputable def muP9 : ℝ := 1e9 / Mpcsi
/-- mu_K = 8.89e6 per Mpc (RPS1's BBN floor) [m^-1] -/
noncomputable def muBBN : ℝ := 8.89e6 / Mpcsi
/-- mu_K = 0.063 per Mpc (RPS1's KiDS-host ceiling) [m^-1] -/
noncomputable def muKiDS : ℝ := 0.063 / Mpcsi

theorem opLaw_le : opLaw ≤ 4 * 3.15 * Gsi * rhob / csi ^ 2 := by
  have hpi := Real.pi_lt_d2
  have hp : 0 < Gsi * rhob / csi ^ 2 := by unfold Gsi rhob Msun pcsi csi; norm_num
  have e1 : opLaw = 4 * π * (Gsi * rhob / csi ^ 2) := by unfold opLaw; ring
  have e2 : 4 * 3.15 * Gsi * rhob / csi ^ 2 = 4 * 3.15 * (Gsi * rhob / csi ^ 2) := by ring
  rw [e1, e2]; nlinarith

theorem opLaw_ge : 4 * 3.14 * Gsi * rhob / csi ^ 2 ≤ opLaw := by
  have hpi := Real.pi_gt_d2
  have hp : 0 < Gsi * rhob / csi ^ 2 := by unfold Gsi rhob Msun pcsi csi; norm_num
  have e1 : opLaw = 4 * π * (Gsi * rhob / csi ^ 2) := by unfold opLaw; ring
  have e2 : 4 * 3.14 * Gsi * rhob / csi ^ 2 = 4 * 3.14 * (Gsi * rhob / csi ^ 2) := by ring
  rw [e1, e2]; nlinarith

/-- L4 at P9 (mu_K = 1e9 / Mpc): the bound exceeds 4e12 times 4 pi G rho_b / c^2 (Python: 4.478e12) -/
theorem L4_P9_ratio : 4e12 * opLaw < coldLB muP9 := by
  have h := opLaw_le
  have : 4e12 * (4 * 3.15 * Gsi * rhob / csi ^ 2) < coldLB muP9 := by
    unfold coldLB muP9 Mpcsi vsi csi Gsi rhob Msun pcsi; norm_num
  linarith

/-- L4 at the BBN floor (mu_K = 8.89e6 / Mpc): ratio above 3e8 (Python: 3.539e8) -/
theorem L4_BBN_ratio : 3e8 * opLaw < coldLB muBBN := by
  have h := opLaw_le
  have : 3e8 * (4 * 3.15 * Gsi * rhob / csi ^ 2) < coldLB muBBN := by
    unfold coldLB muBBN Mpcsi vsi csi Gsi rhob Msun pcsi; norm_num
  linarith

/-- L4 control at the KiDS-host ceiling (mu_K = 0.063 / Mpc): the same bound is BELOW 2e-8 of the operator
    (Python: 1.777e-8): at v3s's own dust stiffness the term is negligible (RPS1's ACTION_ONLY gap) -/
theorem L4_KiDS_ratio : coldLB muKiDS < 2e-8 * opLaw := by
  have h := opLaw_ge
  have : coldLB muKiDS < 2e-8 * (4 * 3.14 * Gsi * rhob / csi ^ 2) := by
    unfold coldLB muKiDS Mpcsi vsi csi Gsi rhob Msun pcsi; norm_num
  linarith

/-- L4 at P9, on any two radii with |Phi1 - Phi2| = (v/c)^2 and any C -/
theorem L4_P9 (a b C : ℝ) (h : |a - b| = (vsi / csi) ^ 2) :
    4e12 * opLaw < max (muP9 ^ 2 * |a + C|) (muP9 ^ 2 * |b + C|) := by
  have h1 := L4_term muP9 a b C
  rw [h] at h1
  have h2 := L4_P9_ratio
  unfold coldLB at h2
  linarith

/-- L4 at the BBN floor, on any two radii with |Phi1 - Phi2| = (v/c)^2 and any C -/
theorem L4_BBN (a b C : ℝ) (h : |a - b| = (vsi / csi) ^ 2) :
    3e8 * opLaw < max (muBBN ^ 2 * |a + C|) (muBBN ^ 2 * |b + C|) := by
  have h1 := L4_term muBBN a b C
  rw [h] at h1
  have h2 := L4_BBN_ratio
  unfold coldLB at h2
  linarith

/-! ## L5: the link, with its condition named -/

/-- the action's static data: a0 > 0, K = 4 pi G (c = 1) > 0, mu_K >= 0, offset C, Lambda; functional `L` -/
structure ActionStatic where
  a0 : ℝ
  K : ℝ
  μK : ℝ
  C : ℝ
  Λ : ℝ
  a0_pos : 0 < a0
  K_pos : 0 < K
  μK_nonneg : 0 ≤ μK

namespace ActionStatic

/-- the static functional L_static (J3) -/
noncomputable def L (A : ActionStatic) (ρ φ p : ℝ) : ℝ := Ldens A.a0 A.K A.μK A.C A.Λ ρ φ p

/-- its spherical Euler-Lagrange expression -/
noncomputable def EL (A : ActionStatic) (ρ φ : ℝ → ℝ) (r : ℝ) : ℝ := ELsph A.a0 A.K A.μK A.C A.Λ ρ φ r

end ActionStatic

/-- NAMED CONDITION: the clock's cold term mu_K^2 (Phi + C) vanishes on the region U where the law is applied -/
def ColdTermAbsent (A : ActionStatic) (φ : ℝ → ℝ) (U : Set ℝ) : Prop := ∀ r ∈ U, A.μK ^ 2 * (φ r + A.C) = 0

/-- spherical data for the action: EL = 0, Phi' > 0 and differentiable, DRV1's matter (G = K/(4 pi)) and regularity -/
structure SphData (A : ActionStatic) where
  φ : ℝ → ℝ
  ρ : ℝ → ℝ
  M : ℝ → ℝ
  gN : ℝ → ℝ
  EL_zero : ∀ r, 0 < r → A.EL ρ φ r = 0
  g_pos : ∀ r, 0 < r → 0 < deriv φ r
  g_diff : ∀ r, 0 < r → DifferentiableAt ℝ (deriv φ) r
  newton : ∀ r, r ≠ 0 → gN r = A.K / (4 * π) * M r / r ^ 2
  mass : ∀ r, 0 < r → HasDerivAt M (4 * π * r ^ 2 * ρ r) r
  reg : Tendsto (fun r => r ^ 2 * (muB (deriv φ r / A.a0) * deriv φ r - gN r)) (𝓝[>] 0) (𝓝 0)

/-- L5: given the action's EL on U (r != 0 there), the AQUAL equation with muB holds on U iff the cold term is absent
    on U: the condition is necessary as well as sufficient -/
theorem L5_aqual_iff_cold (A : ActionStatic) {ρ φ : ℝ → ℝ} {U : Set ℝ} (hU : ∀ r ∈ U, r ≠ 0)
    (hEL : ∀ r ∈ U, A.EL ρ φ r = 0) :
    (∀ r ∈ U, AQUALsph A.a0 A.K ρ φ r) ↔ ColdTermAbsent A φ U := by
  constructor
  · intro h r hr
    have e := (ELsph_iff A.a0_pos A.K_pos A.μK A.C A.Λ ρ φ r).1 (hEL r hr)
    have a := h r hr; unfold AQUALsph at a
    have : r ^ 2 * (A.μK ^ 2 * (φ r + A.C)) = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left (pow_ne_zero 2 (hU r hr))
  · intro h r hr
    have e := (ELsph_iff A.a0_pos A.K_pos A.μK A.C A.Λ ρ φ r).1 (hEL r hr)
    rw [h r hr, mul_zero, add_zero] at e
    exact e

/-- L5: the LINK. ActionStatic + spherical data + ColdTermAbsent on r > 0 => the AQUAL equation with muB, the law
    g_N = muB(g/a0) g = g^2/(a0 + g), and FPC1's cap identity at every r > 0 -/
theorem L5_link (A : ActionStatic) (S : SphData A) (hc : ColdTermAbsent A S.φ (Ioi 0)) :
    (∀ r, 0 < r → AQUALsph A.a0 A.K S.ρ S.φ r) ∧
    ∀ r, 0 < r → S.gN r = muB (deriv S.φ r / A.a0) * deriv S.φ r ∧
      S.gN r = deriv S.φ r ^ 2 / (A.a0 + deriv S.φ r) ∧
      (0 < deriv S.φ r - S.gN r ∧ 1 / (deriv S.φ r - S.gN r) = 1 / deriv S.φ r + 1 / A.a0) := by
  have hA : ∀ r, 0 < r → AQUALsph A.a0 A.K S.ρ S.φ r := fun r hr =>
    ((L5_aqual_iff_cold A (U := Ioi 0) (fun r hr => (ne_of_gt hr)) (fun r hr => S.EL_zero r hr)).2 hc) r hr
  exact ⟨hA, law_of_aqual A.a0_pos A.K_pos hA S.g_pos S.g_diff S.newton S.mass S.reg⟩

/-- L5: ColdTermAbsent at two radii where Phi differs forces mu_K = 0 (a constant C cannot do it) -/
theorem L5_cold_forces_zero (A : ActionStatic) {φ : ℝ → ℝ} {U : Set ℝ} {r1 r2 : ℝ} (h1 : r1 ∈ U) (h2 : r2 ∈ U)
    (hne : φ r1 ≠ φ r2) (hc : ColdTermAbsent A φ U) : A.μK = 0 := by
  by_contra hμ
  have hμ2 : A.μK ^ 2 ≠ 0 := pow_ne_zero 2 hμ
  have a := (mul_eq_zero.1 (hc r1 h1)).resolve_left hμ2
  have b := (mul_eq_zero.1 (hc r2 h2)).resolve_left hμ2
  exact hne (by linarith)

/-- L5: for spherical data (Phi' > 0 on r > 0), ColdTermAbsent on r > 0 iff mu_K = 0: inside action (A), whose mu_K
    is one constant, the named condition IS the cold term switched off on the region -/
theorem L5_cold_iff_muK_zero (A : ActionStatic) (S : SphData A) :
    ColdTermAbsent A S.φ (Ioi 0) ↔ A.μK = 0 := by
  constructor
  · intro hc
    have hdiff : ∀ r ∈ Ioi (0 : ℝ), DifferentiableAt ℝ S.φ r := fun r hr => by
      by_contra hn
      have := S.g_pos r hr
      rw [deriv_zero_of_not_differentiableAt hn] at this
      exact lt_irrefl _ this
    have hmono : StrictMonoOn S.φ (Ioi 0) := by
      refine strictMonoOn_of_deriv_pos (convex_Ioi 0) (fun r hr => (hdiff r hr).continuousAt.continuousWithinAt)
        (fun r hr => ?_)
      rw [interior_Ioi] at hr; exact S.g_pos r hr
    have hlt : S.φ 1 < S.φ 2 := hmono (by norm_num : (1 : ℝ) ∈ Ioi 0) (by norm_num : (2 : ℝ) ∈ Ioi 0)
      (by norm_num)
    exact L5_cold_forces_zero A (by norm_num : (1 : ℝ) ∈ Ioi 0) (by norm_num : (2 : ℝ) ∈ Ioi 0) hlt.ne hc
  · intro h r _; rw [h]; ring

/-- the unit-field instance of the action with stiffness μK (a0 = K = 1, C = Λ = 0) -/
def Aunit (μK : ℝ) (h : 0 ≤ μK) : ActionStatic :=
  { a0 := 1, K := 1, μK := μK, C := 0, Λ := 0, a0_pos := one_pos, K_pos := one_pos, μK_nonneg := h }

/-- the flux of the unit field Phi = r: d/dr[r^2 muB(1) 1] = r -/
theorem unit_flux_deriv (r : ℝ) :
    deriv (fun s => s ^ 2 * (muB (|deriv (fun t : ℝ => t) s| / 1) * deriv (fun t : ℝ => t) s)) r = r := by
  have e : (fun s : ℝ => s ^ 2 * (muB (|deriv (fun t : ℝ => t) s| / 1) * deriv (fun t : ℝ => t) s))
      = fun s => s ^ 2 / 2 := by
    funext s; simp [muB]; ring
  rw [e]
  have := ((hasDerivAt_id r).pow 2).div_const 2
  simp at this; exact this.deriv

/-- spherical data of `Aunit μK`: Phi = r, rho = 1/r + μK^2 r, M = 4 pi (r^2/2 + μK^2 r^4/4), g_N = 1/2 + μK^2 r^2/4 -/
noncomputable def unitData (μK : ℝ) (h : 0 ≤ μK) : SphData (Aunit μK h) where
  φ := fun t => t
  ρ := fun r => 1 / r + μK ^ 2 * r
  M := fun r => 4 * π * (r ^ 2 / 2 + μK ^ 2 * r ^ 4 / 4)
  gN := fun r => 1 / 2 + μK ^ 2 * r ^ 2 / 4
  EL_zero := by
    intro r hr
    show ELsph 1 1 μK 0 0 _ _ r = 0
    rw [ELsph_iff one_pos one_pos, unit_flux_deriv]
    field_simp
    ring
  g_pos := by intro r _; simp
  g_diff := by intro r _; simp
  newton := by
    intro r hr
    show 1 / 2 + μK ^ 2 * r ^ 2 / 4 = 1 / (4 * π) * (4 * π * (r ^ 2 / 2 + μK ^ 2 * r ^ 4 / 4)) / r ^ 2
    have hpi := Real.pi_pos
    field_simp
  mass := by
    intro r hr
    show HasDerivAt (fun r => 4 * π * (r ^ 2 / 2 + μK ^ 2 * r ^ 4 / 4)) (4 * π * r ^ 2 * (1 / r + μK ^ 2 * r)) r
    have h1 := (((hasDerivAt_pow 2 r).div_const 2).add (((hasDerivAt_pow 4 r).const_mul (μK ^ 2)).div_const 4)).const_mul
      (4 * π)
    refine h1.congr_deriv ?_
    have : r ≠ 0 := hr.ne'
    push_cast
    field_simp
  reg := by
    have e : (fun r : ℝ => r ^ 2 * (muB (deriv (fun t : ℝ => t) r / 1) * deriv (fun t : ℝ => t) r
        - (1 / 2 + μK ^ 2 * r ^ 2 / 4))) = fun r => -(μK ^ 2 / 4) * r ^ 4 := by
      funext r; simp [muB]; ring
    show Tendsto (fun r : ℝ => r ^ 2 * (muB (deriv (fun t : ℝ => t) r / 1) * deriv (fun t : ℝ => t) r
        - (1 / 2 + μK ^ 2 * r ^ 2 / 4))) (𝓝[>] 0) (𝓝 0)
    rw [e]
    have : Tendsto (fun r : ℝ => -(μK ^ 2 / 4) * r ^ 4) (𝓝 0) (𝓝 (-(μK ^ 2 / 4) * 0 ^ 4)) :=
      (continuous_const.mul (continuous_pow 4)).tendsto 0
    simpa using this.mono_left nhdsWithin_le_nhds

/-- L5 consistency: an explicit instance (mu_K = 0, Phi = r, rho = 1/r) satisfies every hypothesis of `L5_link`,
    and its conclusion reads g_N = 1/2 = 1^2/(1 + 1) -/
theorem L5_consistent : ∃ (A : ActionStatic) (S : SphData A), ColdTermAbsent A S.φ (Ioi 0) ∧ A.μK = 0 :=
  ⟨Aunit 0 le_rfl, unitData 0 le_rfl, (L5_cold_iff_muK_zero _ _).2 rfl, rfl⟩

/-- a P16 joint exists (S = 1 - exp(-max r 0)), so the next theorem is not vacuous -/
noncomputable def jointInst : P16Joint where
  vstar0 := 1
  H0 := 1
  Hz := fun _ => 1
  R3 := 1
  R3_pos := one_pos
  S := fun r => 1 - Real.exp (-(max r 0))
  S_mono := by
    intro a b hab
    show 1 - Real.exp (-(max a 0)) ≤ 1 - Real.exp (-(max b 0))
    have : max a 0 ≤ max b 0 := max_le_max hab le_rfl
    have := Real.exp_le_exp.2 (neg_le_neg this)
    linarith
  S_cont := by fun_prop
  S_zero := by simp
  S_lt := by show 1 - Real.exp (-(max (1 : ℝ) 0)) < 1; have := Real.exp_pos (-(max (1 : ℝ) 0)); linarith
  S_lim := by
    have h1 : Tendsto (fun r : ℝ => max r 0) atTop atTop :=
      tendsto_atTop_mono (fun r => le_max_left r 0) tendsto_id
    have h2 := (Real.tendsto_exp_neg_atTop_nhds_zero.comp h1).const_sub 1
    simpa using h2

/-- L5, P16 read: DRV1's `P16Joint` carries no condition on the action's static equation. For EVERY joint J there is
    action data with mu_K = 1 > 0 and spherical data solving the action's EL in which the cold term is present and
    the law fails at every r > 0. So ColdTermAbsent is NOT a consequence of P16Joint's fields. -/
theorem L5_P16_not_enough (_J : P16Joint) :
    ∃ (A : ActionStatic) (S : SphData A), 0 < A.μK ∧ ¬ ColdTermAbsent A S.φ (Ioi 0) ∧
      ∀ r, 0 < r → S.gN r ≠ deriv S.φ r ^ 2 / (A.a0 + deriv S.φ r) := by
  refine ⟨Aunit 1 zero_le_one, unitData 1 zero_le_one, one_pos, ?_, ?_⟩
  · intro hc
    have := (L5_cold_iff_muK_zero _ _).1 hc
    exact one_ne_zero this
  · intro r hr
    show 1 / 2 + (1 : ℝ) ^ 2 * r ^ 2 / 4 ≠ deriv (fun t : ℝ => t) r ^ 2 / (1 + deriv (fun t : ℝ => t) r)
    simp
    have : 0 < r ^ 2 := by positivity
    intro h; norm_num at h; nlinarith

theorem L5_P16_not_enough_nonvacuous : Nonempty P16Joint := ⟨jointInst⟩

/-- L5 converse (via FPC1 `T3_F_forced_by_cap`, `muB_cap`): for F_q in the AQUAL class (continuous on [0, inf),
    F_q(0) = 0, F_q'(s) = mu_q(sqrt s) on (0, inf)), the cap principle holds iff F_q is action (A)'s F = 2 Fj on
    [0, inf). "Action (A)'s F" and "cap principle within the AQUAL class" are equivalent premises. -/
theorem L5_converse {μq Fq : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) (hc : ContinuousOn Fq (Ici 0)) (h0 : Fq 0 = 0)
    (hd : ∀ s : ℝ, 0 < s → HasDerivAt Fq (μq (Real.sqrt s)) s) :
    CapPrinciple μq a0 ↔ ∀ s : ℝ, 0 ≤ s → Fq s = 2 * Fj s := by
  constructor
  · intro hcap s hs
    rw [T3_F_forced_by_cap ha hcap hc h0 hd s hs, Fj_eq_half_F]; ring
  · intro hF
    have hmu : ∀ x : ℝ, 0 < x → μq x = muB x := by
      intro x hx
      have hs : 0 < x ^ 2 := by positivity
      have heq : Fq =ᶠ[𝓝 (x ^ 2)] F := by
        filter_upwards [Ioi_mem_nhds hs] with t ht
        rw [hF t (le_of_lt ht), Fj_eq_half_F]; ring
      have h1 := hd (x ^ 2) hs
      have h2 := (F_hasDeriv_muB hs).congr_of_eventuallyEq heq
      have := h1.unique h2
      rwa [Real.sqrt_sq hx.le] at this
    intro g hg
    have hx : 0 < g / a0 := div_pos hg ha
    rw [hmu _ hx]
    exact muB_cap ha g hg

end FPC1A5

#print axioms FPC1A5.Fj_eq_half_F
#print axioms FPC1A5.Fj_hasDeriv
#print axioms FPC1A5.Lgrad_eq_neg_Lrad
#print axioms FPC1A5.Lgrad_hasDeriv
#print axioms FPC1A5.Lgrad_hasDeriv_pos
#print axioms FPC1A5.Lgrad_hasDeriv_neg
#print axioms FPC1A5.Ldens_dphi
#print axioms FPC1A5.Ldens_dp
#print axioms FPC1A5.ELplanar_eq
#print axioms FPC1A5.ELplanar_iff
#print axioms FPC1A5.aqual_flux_deriv_pos
#print axioms FPC1A5.ELsph_eq
#print axioms FPC1A5.ELsph_iff
#print axioms FPC1A5.law_of_aqual
#print axioms FPC1A5.L3_law
#print axioms FPC1A5.L4_half_gap
#print axioms FPC1A5.L4_term
#print axioms FPC1A5.L4_zero
#print axioms FPC1A5.opLaw_le
#print axioms FPC1A5.opLaw_ge
#print axioms FPC1A5.L4_P9_ratio
#print axioms FPC1A5.L4_BBN_ratio
#print axioms FPC1A5.L4_KiDS_ratio
#print axioms FPC1A5.L4_P9
#print axioms FPC1A5.L4_BBN
#print axioms FPC1A5.L5_aqual_iff_cold
#print axioms FPC1A5.L5_link
#print axioms FPC1A5.L5_cold_forces_zero
#print axioms FPC1A5.L5_cold_iff_muK_zero
#print axioms FPC1A5.unit_flux_deriv
#print axioms FPC1A5.unitData
#print axioms FPC1A5.L5_consistent
#print axioms FPC1A5.jointInst
#print axioms FPC1A5.L5_P16_not_enough
#print axioms FPC1A5.L5_P16_not_enough_nonvacuous
#print axioms FPC1A5.L5_converse
