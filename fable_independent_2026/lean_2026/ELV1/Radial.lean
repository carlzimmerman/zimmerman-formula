import ELV1.Variation
import DRV1.Spine
import Mathlib.Analysis.Calculus.FDeriv.Extend

/-!
# ELV1.Radial — form B's radial action: stationary iff DRV1's field equation (step S2b, spherical)

Lane ELV1. Carl's decision (2026-12-10). Information only; kappa = 1/2 and 5.41 FITTED.

The static spherical action of form B, on any interval [a, b]:

    S[phi] = integral_a^b ( r^2 L(phi'(r)) + r^2 rho(r) phi(r) ) dr,
    L(p) = a0^2 / (8 pi G) F(p^2 / a0^2),   F = DRV1's F (postulate P1),

with g = phi' the radial field (DRV1's `StaticSphere.g`). Proved:

* `Lrad_hasDeriv` (E2a): L is differentiable at every real p, including p = 0 where F's sqrt is not differentiable in
  s, with L'(p) = p |p| / (4 pi G (a0 + |p|)); `Lrad'_continuous`: L' is continuous. So L is C^1 on R.
  `Lrad'_pos_eq`: for p > 0, L'(p) = mu(p/a0) p / (4 pi G), DRV1's flux (`DRV1.flux_from_F`).
* `radial_stationary_iff` (E2b): for phi C^2 on [a, b] with phi' > 0 there and rho continuous on [a, b], phi is
  stationary iff DRV1's P-EL statement, d/dr [r^2 mu(g/a0) g] = 4 pi G r^2 rho, holds at every r of [a, b].
* `law_of_stationary`, `staticSphereOfStationary` (E2c): stationarity on every [a, b] inside (0, inf), with DRV1's
  P-matter and P-regularity, gives the law g = nu(g_N/a0) g_N at every r > 0 through DRV1's `spherical_law`, and
  builds a `DRV1.StaticSphere` whose P-EL field is proved, not postulated.
* MUTATE M-a `dropped_r2_not_EL`: the equation with r^2 dropped, d/dr [mu(g/a0) g] = 4 pi G r^2 rho, is NOT the
  Euler-Lagrange equation: g = 1 on [1, 2] with rho = 2 / (4 pi G (a0 + 1) r) is stationary and violates it.

Not claimed: the non-spherical (3-D) variation; this is the radial reduction only.
-/

open Set Filter Topology MeasureTheory intervalIntegral

namespace ELV1

open DRV1

/-- form B's radial kinetic density L(p) = a0^2 / (8 pi G) F(p^2 / a0^2) -/
noncomputable def Lrad (G a0 p : ℝ) : ℝ := a0 ^ 2 / (8 * Real.pi * G) * F (p ^ 2 / a0 ^ 2)

/-- its derivative, L'(p) = p |p| / (4 pi G (a0 + |p|)) -/
noncomputable def Lrad' (G a0 p : ℝ) : ℝ := p * |p| / (4 * Real.pi * G * (a0 + |p|))

/-- the radial action of form B on [a, b] -/
noncomputable def radialAction (G a0 : ℝ) (ρ : ℝ → ℝ) (a b : ℝ) (φ : ℝ → ℝ) : ℝ :=
  action (fun r => r ^ 2) (fun r => r ^ 2 * ρ r) (Lrad G a0) a b φ

/-- the action's own flux, written as DRV1 writes it: for p > 0, L'(p) = mu(p/a0) p / (4 pi G) -/
theorem Lrad'_pos_eq {G a0 p : ℝ} (hG : 0 < G) (ha : 0 < a0) (hp : 0 < p) :
    Lrad' G a0 p = muB (p / a0) * p / (4 * Real.pi * G) := by
  unfold Lrad' muB
  rw [abs_of_pos hp]
  have hpi := Real.pi_pos
  field_simp

theorem Lrad_even (G a0 p : ℝ) : Lrad G a0 (-p) = Lrad G a0 p := by
  simp [Lrad]

theorem Lrad'_continuous {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) : Continuous (Lrad' G a0) := by
  unfold Lrad'
  refine Continuous.div (by fun_prop) (by fun_prop) (fun p => ?_)
  have hpi := Real.pi_pos
  have : 0 < a0 + |p| := by positivity
  have h4 : 0 < 4 * Real.pi * G := by positivity
  exact (mul_pos h4 this).ne'

theorem Lrad_continuous (G a0 : ℝ) : Continuous (Lrad G a0) := by
  unfold Lrad F
  have hs : Continuous fun p : ℝ => Real.sqrt (p ^ 2 / a0 ^ 2) := by fun_prop
  have hl : Continuous fun p : ℝ => Real.log (1 + Real.sqrt (p ^ 2 / a0 ^ 2)) :=
    (continuous_const.add hs).log (fun p => (by positivity : (0:ℝ) < 1 + Real.sqrt (p ^ 2 / a0 ^ 2)).ne')
  exact continuous_const.mul ((((continuous_pow 2).div_const _).sub (continuous_const.mul hs)).add
    (continuous_const.mul hl))

theorem Lrad_hasDeriv_pos {G a0 p : ℝ} (hG : 0 < G) (ha : 0 < a0) (hp : 0 < p) :
    HasDerivAt (Lrad G a0) (Lrad' G a0 p) p := by
  rw [Lrad'_pos_eq hG ha hp]
  exact flux_from_F hG ha hp

/-- E2a: form B's radial density is C^1 on all of R: L'(p) = p |p| / (4 pi G (a0 + |p|)) at every p -/
theorem Lrad_hasDeriv {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (p : ℝ) :
    HasDerivAt (Lrad G a0) (Lrad' G a0 p) p := by
  have hne : ∀ q, q ≠ 0 → HasDerivAt (Lrad G a0) (Lrad' G a0 q) q := by
    intro q hq
    rcases lt_or_gt_of_ne hq with hlt | hgt
    · have h1 := (Lrad_hasDeriv_pos hG ha (neg_pos.2 hlt)).comp q (hasDerivAt_neg q)
      have hfe : (Lrad G a0 ∘ fun x => -x) = Lrad G a0 := by
        funext x; simp [Function.comp, Lrad_even]
      rw [hfe] at h1
      refine h1.congr_deriv ?_
      unfold Lrad'; rw [abs_neg]; ring
    · exact Lrad_hasDeriv_pos hG ha hgt
  by_cases hp : p = 0
  · subst hp
    exact hasDerivAt_of_hasDerivAt_of_ne (fun y hy => hne y hy) (Lrad_continuous G a0).continuousAt
      (Lrad'_continuous hG ha).continuousAt
  · exact hne p hp

/-- the flux in the region g > 0: Q(p) = p^2 / (4 pi G (a0 + p)) -/
noncomputable def Qf (G a0 p : ℝ) : ℝ := p ^ 2 / (4 * Real.pi * G * (a0 + p))

/-- Q'(p) = p (2 a0 + p) / (4 pi G (a0 + p)^2) -/
noncomputable def Qf' (G a0 p : ℝ) : ℝ := p * (2 * a0 + p) / (4 * Real.pi * G * (a0 + p) ^ 2)

theorem Qf_hasDeriv {G a0 p : ℝ} (hG : 0 < G) (hp : 0 < a0 + p) :
    HasDerivAt (Qf G a0) (Qf' G a0 p) p := by
  have hpi := Real.pi_pos
  have hden : HasDerivAt (fun q => 4 * Real.pi * G * (a0 + q)) (4 * Real.pi * G) p := by
    simpa using ((hasDerivAt_id p).const_add a0).const_mul (4 * Real.pi * G)
  have h := (hasDerivAt_pow 2 p).div hden (by positivity)
  unfold Qf Qf'
  refine h.congr_deriv ?_
  field_simp
  ring

theorem Lrad'_eq_Qf {G a0 p : ℝ} (hp : 0 < p) : Lrad' G a0 p = Qf G a0 p := by
  unfold Lrad' Qf; rw [abs_of_pos hp]; ring

/-- the derivative of the flux J(s) = s^2 L'(phi'(s)) where phi' > 0 -/
noncomputable def Jrad' (G a0 : ℝ) (φ1 φ2 : ℝ → ℝ) (r : ℝ) : ℝ :=
  2 * r * Lrad' G a0 (φ1 r) + r ^ 2 * (Qf' G a0 (φ1 r) * φ2 r)

theorem Jrad_hasDeriv {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {φ1 φ2 : ℝ → ℝ} {r : ℝ}
    (hφ1 : HasDerivAt φ1 (φ2 r) r) (hg : 0 < φ1 r) :
    HasDerivAt (fun s => s ^ 2 * Lrad' G a0 (φ1 s)) (Jrad' G a0 φ1 φ2 r) r := by
  have hQ := (Qf_hasDeriv (a0 := a0) hG (by linarith : 0 < a0 + φ1 r)).comp r hφ1
  have hev : (fun s => Lrad' G a0 (φ1 s)) =ᶠ[𝓝 r] (Qf G a0 ∘ φ1) := by
    filter_upwards [hφ1.continuousAt.eventually (lt_mem_nhds hg)] with s hs
    exact Lrad'_eq_Qf hs
  have hL := hQ.congr_of_eventuallyEq hev
  have h2 := (hasDerivAt_pow 2 r).mul hL
  unfold Jrad'
  refine h2.congr_deriv ?_
  push_cast; ring

/-- DRV1's flux r^2 mu(g/a0) g is 4 pi G times the action's flux r^2 L'(g), where g > 0 -/
theorem drv1_flux_eq {G a0 p s : ℝ} (hG : 0 < G) (ha : 0 < a0) (hp : 0 < p) :
    s ^ 2 * (muB (p / a0) * p) = 4 * Real.pi * G * (s ^ 2 * Lrad' G a0 p) := by
  rw [Lrad'_pos_eq hG ha hp]
  have hpi := Real.pi_pos
  field_simp

/-- E2b: FORM B'S RADIAL ACTION IS STATIONARY IFF DRV1'S FIELD EQUATION HOLDS. For phi C^2 on [a, b] with phi' > 0
    there and rho continuous on [a, b]: phi is a critical point of S on [a, b] iff
    d/dr [r^2 mu(phi'/a0) phi'] = 4 pi G r^2 rho at every r in [a, b] (DRV1's P-EL, `StaticSphere.EL`) -/
theorem radial_stationary_iff {G a0 a b : ℝ} (hG : 0 < G) (ha : 0 < a0) (hab : a < b)
    {φ φ1 φ2 ρ : ℝ → ℝ}
    (hφ : ∀ r ∈ Icc a b, HasDerivAt φ (φ1 r) r) (hφ1 : ∀ r ∈ Icc a b, HasDerivAt φ1 (φ2 r) r)
    (hφ2 : ContinuousOn φ2 (Icc a b)) (hg : ∀ r ∈ Icc a b, 0 < φ1 r) (hρ : ContinuousOn ρ (Icc a b)) :
    Stationary (fun r => r ^ 2) (fun r => r ^ 2 * ρ r) (Lrad G a0) a b φ ↔
      ∀ r ∈ Icc a b, HasDerivAt (fun s => s ^ 2 * (muB (φ1 s / a0) * φ1 s))
        (G * (4 * Real.pi * r ^ 2 * ρ r)) r := by
  have hpi := Real.pi_pos
  have hφ1c : ContinuousOn φ1 (Icc a b) := fun r hr => (hφ1 r hr).continuousAt.continuousWithinAt
  have hJ'c : ContinuousOn (Jrad' G a0 φ1 φ2) (Icc a b) := by
    unfold Jrad' Qf'
    refine (continuousOn_const.mul continuousOn_id |>.mul
      ((Lrad'_continuous hG ha).comp_continuousOn hφ1c)).add
      (continuousOn_id.pow 2 |>.mul (ContinuousOn.mul ?_ hφ2))
    refine ContinuousOn.div (hφ1c.mul (continuousOn_const.add hφ1c))
      (continuousOn_const.mul ((continuousOn_const.add hφ1c).pow 2)) (fun r hr => ?_)
    have := hg r hr
    have : 0 < a0 + φ1 r := by linarith
    positivity
  rw [stationary_iff_EL (k := fun r => r ^ 2) (j := fun r => r ^ 2 * ρ r) (J' := Jrad' G a0 φ1 φ2) (φ1 := φ1) hab (Lrad_hasDeriv hG ha)
    (Lrad'_continuous hG ha) (continuous_pow 2).continuousOn
    ((continuous_pow 2).continuousOn.mul hρ) hφ hφ1c
    (fun r hr => Jrad_hasDeriv hG ha (hφ1 r hr) (hg r hr)) hJ'c]
  have hflux : ∀ r ∈ Icc a b, HasDerivAt (fun s => s ^ 2 * (muB (φ1 s / a0) * φ1 s))
      (4 * Real.pi * G * Jrad' G a0 φ1 φ2 r) r := by
    intro r hr
    have h := (Jrad_hasDeriv hG ha (hφ1 r hr) (hg r hr)).const_mul (4 * Real.pi * G)
    refine h.congr_of_eventuallyEq ?_
    filter_upwards [(hφ1 r hr).continuousAt.eventually (lt_mem_nhds (hg r hr))] with s hs
    exact drv1_flux_eq hG ha hs
  constructor
  · intro h r hr
    refine (hflux r hr).congr_deriv ?_
    rw [h r hr]; ring
  · intro h r hr
    have hu := (hflux r hr).unique (h r hr)
    have h4 : (4 * Real.pi * G) ≠ 0 := by positivity
    have : 4 * Real.pi * G * Jrad' G a0 φ1 φ2 r = 4 * Real.pi * G * (r ^ 2 * ρ r) := by
      rw [hu]; ring
    exact mul_left_cancel₀ h4 this

/-- E2c: P-EL from stationarity. If phi (C^2 on (0, inf), phi' > 0, rho continuous) is stationary on every
    [a, b] inside (0, inf), DRV1's P-EL holds at every r > 0 -/
theorem EL_of_stationary {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {φ φ1 φ2 ρ : ℝ → ℝ}
    (hφ : ∀ r, 0 < r → HasDerivAt φ (φ1 r) r) (hφ1 : ∀ r, 0 < r → HasDerivAt φ1 (φ2 r) r)
    (hφ2 : ContinuousOn φ2 (Ioi 0)) (hg : ∀ r, 0 < r → 0 < φ1 r) (hρ : ContinuousOn ρ (Ioi 0))
    (hstat : ∀ a b, 0 < a → a < b →
      Stationary (fun r => r ^ 2) (fun r => r ^ 2 * ρ r) (Lrad G a0) a b φ) :
    ∀ r, 0 < r → HasDerivAt (fun s => s ^ 2 * (muB (φ1 s / a0) * φ1 s))
      (G * (4 * Real.pi * r ^ 2 * ρ r)) r := by
  intro r hr
  have ha2 : 0 < r / 2 := by positivity
  have hab : r / 2 < 2 * r := by linarith
  have hsub : Icc (r / 2) (2 * r) ⊆ Ioi 0 := fun s hs => lt_of_lt_of_le ha2 hs.1
  have := (radial_stationary_iff hG ha hab (fun s hs => hφ s (hsub hs)) (fun s hs => hφ1 s (hsub hs))
    (hφ2.mono hsub) (fun s hs => hg s (hsub hs)) (hρ.mono hsub)).mp (hstat _ _ ha2 hab)
  exact this r ⟨by linarith, by linarith⟩

/-- E2c: ACTION => LAW with P2 replaced by stationarity: g = nu(g_N/a0) g_N at every r > 0 -/
theorem law_of_stationary {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {φ φ1 φ2 ρ gN M : ℝ → ℝ}
    (hφ : ∀ r, 0 < r → HasDerivAt φ (φ1 r) r) (hφ1 : ∀ r, 0 < r → HasDerivAt φ1 (φ2 r) r)
    (hφ2 : ContinuousOn φ2 (Ioi 0)) (hg : ∀ r, 0 < r → 0 < φ1 r) (hρ : ContinuousOn ρ (Ioi 0))
    (hstat : ∀ a b, 0 < a → a < b →
      Stationary (fun r => r ^ 2) (fun r => r ^ 2 * ρ r) (Lrad G a0) a b φ)
    (hN : ∀ r, r ≠ 0 → gN r = G * M r / r ^ 2)
    (hM : ∀ r, 0 < r → HasDerivAt M (4 * Real.pi * r ^ 2 * ρ r) r)
    (hreg : Tendsto (fun r => r ^ 2 * (muB (φ1 r / a0) * φ1 r - gN r)) (𝓝[>] 0) (𝓝 0))
    (hgN : ∀ r, 0 < r → 0 < gN r) :
    ∀ r, 0 < r → φ1 r = nuB (gN r / a0) * gN r :=
  spherical_law ha (EL_of_stationary hG ha hφ hφ1 hφ2 hg hρ hstat) hN hM hreg hg hgN

/-- E2c: a `DRV1.StaticSphere` whose P-EL field is PROVED from stationarity of the radial action -/
noncomputable def staticSphereOfStationary {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0)
    {φ φ1 φ2 ρ gN M : ℝ → ℝ}
    (hφ : ∀ r, 0 < r → HasDerivAt φ (φ1 r) r) (hφ1 : ∀ r, 0 < r → HasDerivAt φ1 (φ2 r) r)
    (hφ2 : ContinuousOn φ2 (Ioi 0)) (hg : ∀ r, 0 < r → 0 < φ1 r) (hρ : ContinuousOn ρ (Ioi 0))
    (hstat : ∀ a b, 0 < a → a < b →
      Stationary (fun r => r ^ 2) (fun r => r ^ 2 * ρ r) (Lrad G a0) a b φ)
    (hN : ∀ r, r ≠ 0 → gN r = G * M r / r ^ 2)
    (hM : ∀ r, 0 < r → HasDerivAt M (4 * Real.pi * r ^ 2 * ρ r) r)
    (hreg : Tendsto (fun r => r ^ 2 * (muB (φ1 r / a0) * φ1 r - gN r)) (𝓝[>] 0) (𝓝 0))
    (hMpos : ∀ r, 0 < r → 0 < M r) (hρnn : ∀ r, 0 < r → 0 ≤ ρ r) : StaticSphere G a0 where
  g := φ1
  gN := gN
  M := M
  ρ := ρ
  EL := EL_of_stationary hG ha hφ hφ1 hφ2 hg hρ hstat
  newton := hN
  mass := hM
  reg := hreg
  g_pos := hg
  M_pos := hMpos
  ρ_nonneg := hρnn

/-! ## MUTATE M-a: dropping the r^2 does not give the Euler-Lagrange equation -/

/-- g = 1 on [1, 2] with rho = 2 / (4 pi G (a0 + 1) r) is a critical point of form B's radial action -/
theorem unit_field_stationary {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) :
    Stationary (fun r => r ^ 2) (fun r => r ^ 2 * (2 / (4 * Real.pi * G * (a0 + 1) * r))) (Lrad G a0) 1 2
      (fun r => r) := by
  have hpi := Real.pi_pos
  have hρc : ContinuousOn (fun r : ℝ => 2 / (4 * Real.pi * G * (a0 + 1) * r)) (Icc 1 2) := by
    refine continuousOn_const.div (by fun_prop) (fun r hr => ?_)
    have : 0 < r := by linarith [hr.1]
    positivity
  rw [radial_stationary_iff (φ1 := fun _ => 1) (φ2 := fun _ => 0) hG ha (by norm_num)
    (fun r _ => hasDerivAt_id' r) (fun r _ => hasDerivAt_const r 1) continuousOn_const
    (fun _ _ => one_pos) hρc]
  intro r hr
  have hr0 : 0 < r := by linarith [hr.1]
  have h := (hasDerivAt_pow 2 r).mul_const (muB (1 / a0) * 1)
  refine h.congr_deriv ?_
  unfold muB
  field_simp
  ring

/-- MUTATE M-a: the field equation with r^2 dropped, d/dr [mu(g/a0) g] = 4 pi G r^2 rho, FAILS for that critical
    point: its left side is constant, its right side is not zero -/
theorem dropped_r2_not_EL {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) :
    Stationary (fun r => r ^ 2) (fun r => r ^ 2 * (2 / (4 * Real.pi * G * (a0 + 1) * r))) (Lrad G a0) 1 2
      (fun r => r) ∧
    ¬ ∀ r ∈ Icc (1 : ℝ) 2, HasDerivAt (fun s => muB ((fun _ => (1 : ℝ)) s / a0) * (fun _ => (1 : ℝ)) s)
        (G * (4 * Real.pi * r ^ 2 * (2 / (4 * Real.pi * G * (a0 + 1) * r)))) r := by
  refine ⟨unit_field_stationary hG ha, fun h => ?_⟩
  have h1 := (h 1 ⟨le_rfl, by norm_num⟩).unique (hasDerivAt_const (1 : ℝ) (muB (1 / a0) * 1))
  have hpi := Real.pi_pos
  have : G * (4 * Real.pi * 1 ^ 2 * (2 / (4 * Real.pi * G * (a0 + 1) * 1))) = 2 / (a0 + 1) := by
    field_simp
  rw [this] at h1
  have : 0 < 2 / (a0 + 1) := by positivity
  linarith

end ELV1
