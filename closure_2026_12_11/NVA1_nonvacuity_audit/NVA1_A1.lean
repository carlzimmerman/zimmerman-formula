import DRV1.Spine
import DRV1.Newton
import Mathlib.Analysis.Calculus.BumpFunction.InnerProduct
import Mathlib.Analysis.Calculus.BumpFunction.Normed

/-!
# NVA1 part A1: non-vacuity witnesses for the spine's names with prefixes Law, Newton, Scale, FormB, StaticSphere, Field

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Lane NVA1 (closure_2026_12_11/NVA1_nonvacuity_audit/FROZEN_CRITERIA.md). For every listed theorem with hypotheses, a
named theorem below applies the record's theorem to explicit arguments that meet all of its hypotheses at once.
Numeric instances are placeholders (1, 7/10, ...), not footing values.

Witnesses for classes of functions:
* `sphere1`: a StaticSphere at G = a0 = 1 with mass profile M(r) = 1 + pi r^4 and density rho(r) = r (not zero, not
  constant); `sphere1_rho_ne_zero`, `sphere1_rho_nonconst`, `sphere1_g_pos` show it is not trivial. It is built by the
  general constructor `sphereOfMass` (every positive mass profile with a non-negative density gives a StaticSphere).
* `bump`: a smooth bump on R^3 (radii 1 and 2) with value 1 at the origin; C^2 with compact support, `bump_zero`.
* the decaying harmonic function class of `harmonic_decay_zero` and the zero-derivative class of
  `rho_const_of_bianchi` / `a0_const` hold only the zero / constant elements BY DESIGN (that is their conclusion);
  their witnesses are the zero function and a non-zero constant.
-/

open Filter Topology Real MeasureTheory

namespace NVA1.A1

open DRV1

/-! ## Law (all hypotheses are real-parameter inequalities) -/

theorem w_F_hasDeriv : True := by have _h := DRV1.F_hasDeriv (s := (1 : ℝ)) one_pos; trivial
theorem w_F_prime_pos : True := by have _h := DRV1.F_prime_pos (s := (1 : ℝ)) one_pos; trivial
theorem w_deep_form : True := by
  have _h := DRV1.deep_form (a0 := (1 : ℝ)) (gN := 1) one_pos one_pos; trivial
theorem w_ellipticity : True := by have _h := DRV1.ellipticity (x := (1 : ℝ)) one_pos; trivial
theorem w_flux_from_F : True := by
  have _h := DRV1.flux_from_F (G := (1 : ℝ)) (a0 := 1) (g := 1) one_pos one_pos one_pos; trivial
theorem w_gauss_iff_law : True := by
  have _h := DRV1.gauss_iff_law (a0 := (1 : ℝ)) (gN := 1) (g := 1) one_pos one_pos; trivial
theorem w_law_iff_nu : True := by
  have _h := DRV1.law_iff_nu (a0 := (1 : ℝ)) (gN := 1) (g := 1) one_pos one_pos one_pos; trivial
theorem w_muB_eq_Fprime : True := by have _h := DRV1.muB_eq_Fprime (x := (1 : ℝ)) one_pos; trivial
theorem w_muB_inv_iff : True := by
  have _h := DRV1.muB_inv_iff (x := (1 : ℝ)) (y := 1) one_pos one_pos; trivial
theorem w_newton_excess : True := by
  have _h := DRV1.newton_excess (a0 := (1 : ℝ)) (gN := 1) one_pos one_pos; trivial
theorem w_nuB_deriv_neg : True := by have _h := DRV1.nuB_deriv_neg (y := (1 : ℝ)) one_pos; trivial
theorem w_nuB_ge_one : True := by have _h := DRV1.nuB_ge_one (y := (1 : ℝ)) one_pos; trivial
theorem w_nuB_hasDeriv : True := by have _h := DRV1.nuB_hasDeriv (y := (1 : ℝ)) one_pos; trivial
theorem w_nuB_mul_sqrt : True := by have _h := DRV1.nuB_mul_sqrt (y := (1 : ℝ)) one_pos; trivial
theorem w_nuB_newton_bound : True := by have _h := DRV1.nuB_newton_bound (y := (1 : ℝ)) one_pos; trivial
theorem w_nuB_root : True := by have _h := DRV1.nuB_root (y := (1 : ℝ)) one_pos; trivial
theorem w_ynu_deriv_gt_one : True := by have _h := DRV1.ynu_deriv_gt_one (y := (1 : ℝ)) one_pos; trivial
theorem w_ynu_hasDeriv : True := by have _h := DRV1.ynu_hasDeriv (y := (1 : ℝ)) one_pos; trivial
/-- no hypotheses: restated -/
theorem w_nuB_newton : Tendsto nuB atTop (𝓝 1) := DRV1.nuB_newton
theorem w_nuB_deep : Tendsto (fun y => nuB y * Real.sqrt y) (𝓝[>] 0) (𝓝 1) := DRV1.nuB_deep

/-! ## Scale -/

theorem w_btfr : True := by
  have _h := DRV1.btfr (G := (1 : ℝ)) (M := 1) (a0 := 1) one_pos one_pos one_pos; trivial
theorem w_btfr_tied : True := by
  have _h := DRV1.btfr_tied (G := (1 : ℝ)) (M := 1) (κ := 1 / 2) (c := 1) (ρ := 1)
    one_pos one_pos (by norm_num) one_pos one_pos; trivial
theorem w_dim_unique : (1 : ℚ) = 1 ∧ (1 : ℚ) / 2 = 1 / 2 ∧ (1 : ℚ) / 2 = 1 / 2 :=
  (DRV1.dim_unique 1 (1 / 2) (1 / 2)).mp (by norm_num)
theorem w_Zfoot_eq : Zfoot = Real.sqrt (32 * π / 3) := DRV1.Zfoot_eq
theorem w_Z_bounds : 5.7888 < Zfoot ∧ Zfoot < 5.7889 := DRV1.Z_bounds
theorem w_a0_alt_general : True := by
  have _h := DRV1.a0_alt_general (κ := (1 / 2 : ℝ)) (c := 1) (G := 1) (H := 1) one_pos one_pos; trivial
theorem w_a0_alt_footing : True := by
  have _h := DRV1.a0_alt_footing (κ := (1 / 2 : ℝ)) (c := 1) (G := 1) (H := 1) rfl one_pos one_pos; trivial
theorem w_a0_canonical_footing : True := by
  have _h := DRV1.a0_canonical_footing (κ := (1 / 2 : ℝ)) (c := 1) (G := 1) (H := 1) (ΩΛ := 7 / 10)
    rfl one_pos one_pos (by norm_num); trivial
theorem w_a0_canonical_general : True := by
  have _h := DRV1.a0_canonical_general (κ := (1 / 2 : ℝ)) (c := 1) (G := 1) (ρ := 1) (ΩΛ := 7 / 10)
    (by norm_num); trivial
theorem w_footing_ratio : True := by
  have _h := DRV1.footing_ratio (κ := (1 / 2 : ℝ)) (c := 1) (G := 1) (H := 1) (ΩΛ := 7 / 10)
    (by norm_num) one_pos one_pos one_pos (by norm_num); trivial
theorem w_a0_lambda_form : True := by
  have _h := DRV1.a0_lambda_form (κ := (1 / 2 : ℝ)) (c := 1) (G := 1) (Λ := 1) rfl one_pos one_pos zero_le_one
  trivial
theorem w_kappa_of_a0 : True := by
  have _h := DRV1.kappa_of_a0 (κ := (1 / 2 : ℝ)) (c := 1) (G := 1) (ρ := 1) one_pos one_pos one_pos; trivial

/-- the zero-derivative class of `rho_const_of_bianchi` / `a0_const`: a non-zero constant meets it (the class is
    the constants BY DESIGN: that is the theorem's conclusion) -/
theorem w_rho_const_of_bianchi : (fun _ : ℝ => (7 : ℝ)) 3 = (fun _ : ℝ => (7 : ℝ)) 0 :=
  DRV1.rho_const_of_bianchi (ρΛ := fun _ => (7 : ℝ)) (fun t => hasDerivAt_const t 7) 3
theorem w_a0_const : True := by
  have _h := DRV1.a0_const (κ := (1 / 2 : ℝ)) (c := 1) (G := 1) (ρΛ := fun _ => (7 : ℝ))
    (fun t => hasDerivAt_const t 7) 3
  trivial
/-- and the class holds nothing but constants (by design; stated so) -/
theorem zero_deriv_class_is_constants {ρΛ : ℝ → ℝ} (hd : ∀ t, HasDerivAt ρΛ 0 t) :
    ρΛ = fun _ => ρΛ 0 := funext (DRV1.rho_const_of_bianchi hd)

/-! ## FormB: an explicit model of the postulate structure (the same numbers as `FormB.consistent`) -/

/-- explicit model (placeholder numbers, not data) -/
noncomputable def P0 : DRV1.FormB :=
  { G := 1, c := 1, hG := one_pos, hc := one_pos, H0 := 1, hH0 := one_pos, ΩΛ := 7 / 10,
    hΩΛ := by norm_num, κ := 1 / 2, κ_fitted := rfl, X := 541 / 100, X_fitted := rfl, Lstar := 1,
    Lstar_pos := one_pos }

theorem w_FormB_consistent : Nonempty DRV1.FormB := DRV1.FormB.consistent
theorem w_FormB_a0_alt_value : True := by have _h := DRV1.FormB.a0_alt_value P0; trivial
theorem w_FormB_a0_canonical_value : True := by have _h := DRV1.FormB.a0_canonical_value P0; trivial
theorem w_FormB_footings_ratio : True := by have _h := DRV1.FormB.footings_ratio P0; trivial
theorem w_FormB_a0_lambda_value : True := by
  have _h := DRV1.FormB.a0_lambda_value P0 (Λ := 1) zero_le_one; trivial
theorem w_FormB_btfr_limit : True := by
  have _h1 := DRV1.FormB.btfr_limit P0 .canonical (M := 1) one_pos
  have _h2 := DRV1.FormB.btfr_limit P0 .alt (M := 1) one_pos
  trivial
theorem w_FormB_hot_baryon_fraction : True := by
  have _h := DRV1.FormB.hot_baryon_fraction P0 (Mb := 1) one_pos; trivial
/-- the screen length field `Lstar` is data; the model carries a positive value -/
theorem w_FormB_Lstar : 0 < P0.Lstar := P0.Lstar_pos

/-! ## StaticSphere: a non-trivial system with a non-zero, non-constant density -/

/-- every positive mass profile with a non-negative density, with g given by the law, is a StaticSphere -/
noncomputable def sphereOfMass {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (M ρ : ℝ → ℝ)
    (hMd : ∀ r, 0 < r → HasDerivAt M (4 * π * r ^ 2 * ρ r) r)
    (hMp : ∀ r, 0 < r → 0 < M r) (hρ : ∀ r, 0 < r → 0 ≤ ρ r) : DRV1.StaticSphere G a0 where
  g := fun r => nuB (G * M r / r ^ 2 / a0) * (G * M r / r ^ 2)
  gN := fun r => G * M r / r ^ 2
  M := M
  ρ := ρ
  EL := by
    intro r hr
    have hev : (fun s => s ^ 2 * (muB (nuB (G * M s / s ^ 2 / a0) * (G * M s / s ^ 2) / a0) *
        (nuB (G * M s / s ^ 2 / a0) * (G * M s / s ^ 2)))) =ᶠ[𝓝 r] fun s => G * M s := by
      filter_upwards [lt_mem_nhds hr] with s hs
      have hMs := hMp s hs
      have hgN : 0 < G * M s / s ^ 2 := by positivity
      have hg : 0 < nuB (G * M s / s ^ 2 / a0) * (G * M s / s ^ 2) :=
        mul_pos (by unfold nuB; positivity) hgN
      have h1 := (law_iff_nu ha hg hgN).mpr rfl
      have h2 := (gauss_iff_law ha hg).mpr h1
      rw [h2]; field_simp
    exact ((hMd r hr).const_mul G).congr_of_eventuallyEq hev
  newton := fun _ _ => rfl
  mass := hMd
  reg := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : 0 < s := hs
    have hMs := hMp s hs'
    have hgN : 0 < G * M s / s ^ 2 := by positivity
    have hg : 0 < nuB (G * M s / s ^ 2 / a0) * (G * M s / s ^ 2) :=
      mul_pos (by unfold nuB; positivity) hgN
    have h1 := (law_iff_nu ha hg hgN).mpr rfl
    have h2 := (gauss_iff_law ha hg).mpr h1
    rw [h2]; ring
  g_pos := fun r hr => by
    have hMr := hMp r hr
    exact mul_pos (by unfold nuB; positivity) (by positivity)
  M_pos := hMp
  ρ_nonneg := hρ

theorem massProfile_hasDeriv (r : ℝ) :
    HasDerivAt (fun s : ℝ => 1 + π * s ^ 4) (4 * π * r ^ 2 * r) r := by
  have h := ((hasDerivAt_pow 4 r).const_mul π).const_add 1
  refine h.congr_deriv ?_
  push_cast; ring

/-- the witness system: G = a0 = 1, M(r) = 1 + pi r^4, rho(r) = r -/
noncomputable def sphere1 : DRV1.StaticSphere 1 1 :=
  sphereOfMass one_pos one_pos (fun s => 1 + π * s ^ 4) (fun s => s)
    (fun r _ => massProfile_hasDeriv r) (fun r _ => by have := Real.pi_pos; positivity)
    (fun _ hr => hr.le)

/-- non-triviality: the density is not zero -/
theorem sphere1_rho_ne_zero : sphere1.ρ 1 ≠ 0 := by
  show (1 : ℝ) ≠ 0; norm_num

/-- non-triviality: the density is not constant -/
theorem sphere1_rho_nonconst : sphere1.ρ 1 ≠ sphere1.ρ 2 := by
  show (1 : ℝ) ≠ 2; norm_num

/-- non-triviality: the field is positive -/
theorem sphere1_g_pos : 0 < sphere1.g 1 := sphere1.g_pos 1 one_pos

/-- the record's own point-mass model also meets the structure -/
noncomputable def pm1 : DRV1.StaticSphere 1 1 := DRV1.StaticSphere.pointMass one_pos one_pos 1 one_pos
theorem w_pointMass : 0 < pm1.M 1 := pm1.M_pos 1 one_pos

/-- the field `StaticSphere.EL` holds for the witness (a field of the structure, modelled) -/
theorem w_StaticSphere_EL : ∀ r, 0 < r →
    HasDerivAt (fun s => s ^ 2 * (muB (sphere1.g s / 1) * sphere1.g s)) (1 * (4 * π * r ^ 2 * sphere1.ρ r)) r :=
  sphere1.EL

theorem w_StaticSphere_law : ∀ r, 0 < r → sphere1.g r = nuB (sphere1.gN r / 1) * sphere1.gN r :=
  sphere1.law one_pos one_pos
theorem w_StaticSphere_law_rule4 : ∀ r, 0 < r → sphere1.g r ^ 2 / (1 + sphere1.g r) = sphere1.gN r :=
  sphere1.law_rule4 one_pos
theorem w_StaticSphere_newton_limit : True := by
  have _h := sphere1.newton_limit one_pos one_pos (r := 1) one_pos; trivial
theorem w_StaticSphere_deep : True := by
  have _h := sphere1.deep one_pos one_pos (r := 1) one_pos; trivial
theorem w_StaticSphere_phantom : True := by
  have _h := sphere1.phantom one_pos one_pos (r := 1) one_pos; trivial
theorem w_StaticSphere_lensing : True := by
  have _h := sphere1.lensing one_pos one_pos (r := 1) one_pos (dΦ := sphere1.g 1) rfl; trivial

/-! ## Field (functions g, gN, M, rho): the witness system's fields -/

theorem w_gauss_flux_deriv : True := by
  have _h := DRV1.gauss_flux_deriv (r₀ := 1) one_ne_zero sphere1.newton (sphere1.mass 1 one_pos); trivial
theorem w_gauss_form : ∀ r, 0 < r → muB (sphere1.g r / 1) * sphere1.g r = sphere1.gN r :=
  DRV1.gauss_form sphere1.EL sphere1.newton sphere1.mass sphere1.reg
theorem w_spherical_law : ∀ r, 0 < r → sphere1.g r = nuB (sphere1.gN r / 1) * sphere1.gN r :=
  DRV1.spherical_law one_pos sphere1.EL sphere1.newton sphere1.mass sphere1.reg sphere1.g_pos
    (fun _ hr => sphere1.gN_pos one_pos hr)
theorem w_spherical_law_rule4 : ∀ r, 0 < r → sphere1.g r ^ 2 / (1 + sphere1.g r) = sphere1.gN r :=
  DRV1.spherical_law_rule4 one_pos sphere1.EL sphere1.newton sphere1.mass sphere1.reg sphere1.g_pos

/-! ## Newton: a C^2 (indeed smooth) compactly supported density that is not zero -/

/-- a smooth bump on R^3 centred at the origin, radii 1 and 2 -/
noncomputable def bumpS : ContDiffBump (0 : E3) := ⟨1, 2, one_pos, by norm_num⟩

noncomputable def bump : E3 → ℝ := ⇑bumpS

theorem bump_contDiff : ContDiff ℝ 2 bump := bumpS.contDiff
theorem bump_compact : HasCompactSupport bump := bumpS.hasCompactSupport
theorem bump_continuous : Continuous bump := bumpS.continuous

/-- non-triviality: the bump is 1 at the origin -/
theorem bump_zero : bump 0 = 1 :=
  bumpS.one_of_mem_closedBall (Metric.mem_closedBall_self bumpS.rIn_pos.le)

theorem bump_ne_zero : bump ≠ 0 := by
  intro h; have := congrFun h 0; rw [bump_zero] at this; simp at this

theorem w_kernel_locInt : LocallyIntegrable (fun x : E3 => ‖x‖⁻¹) volume := DRV1.kernel_locInt
theorem w_mass_source : ∫ s : E3, 3 * (1 + ‖s‖ ^ 2) ^ (-(5 : ℝ) / 2) = 4 * Real.pi := DRV1.mass_source
theorem w_lap_kEps : True := by have _h := DRV1.lap_kEps (eps := (1 : ℝ)) one_pos 0; trivial
theorem w_newtonPot_contDiff : ContDiff ℝ 2 (newtonPot 1 bump) :=
  DRV1.newtonPot_contDiff 1 bump_compact bump_contDiff
theorem w_newtonPot_decay : Tendsto (newtonPot 1 bump) (cocompact E3) (𝓝 0) :=
  DRV1.newtonPot_decay 1 bump_continuous bump_compact
theorem w_approx_identity : Tendsto (fun eps => ∫ t, 3 * eps ^ 2 * (‖t‖ ^ 2 + eps ^ 2) ^ (-(5 : ℝ) / 2) * bump t)
    (𝓝[>] 0) (𝓝 (4 * Real.pi * 1)) := by
  have h := DRV1.approx_identity bump_continuous bump_compact
  rwa [bump_zero] at h
theorem w_ibp_kEps : True := by
  have _h := DRV1.ibp_kEps (eps := (1 : ℝ)) one_pos bump_contDiff bump_compact; trivial
theorem w_kernel_lap_identity : ∫ t, ‖t‖⁻¹ * lap3 bump t = -(4 * Real.pi * 1) := by
  have h := DRV1.kernel_lap_identity bump_contDiff bump_compact
  rwa [bump_zero] at h
theorem w_lap_convK : True := by
  have _h := DRV1.lap_convK bump_contDiff bump_compact 0; trivial
theorem w_remove_reg : True := by
  have _h := DRV1.remove_reg bump_continuous bump_compact; trivial
/-- Poisson's equation for the witness, with a non-zero right-hand side at the origin -/
theorem w_newton_poisson : lap3 (newtonPot 1 bump) 0 = 4 * Real.pi * 1 * 1 := by
  have h := DRV1.newton_poisson 1 bump_contDiff bump_compact 0
  rwa [bump_zero] at h
theorem w_newton_poisson_nontrivial : lap3 (newtonPot 1 bump) 0 ≠ 0 := by
  rw [w_newton_poisson]; have := Real.pi_pos; positivity
/-- uniqueness: the record's potential itself meets every hypothesis (u is not zero: its Laplacian is not) -/
theorem w_poisson_unique_decaying : newtonPot 1 bump = newtonPot 1 bump :=
  DRV1.poisson_unique_decaying 1 bump_contDiff bump_compact w_newtonPot_contDiff
    (fun x => DRV1.newton_poisson 1 bump_contDiff bump_compact x) w_newtonPot_decay

/-- the class of `harmonic_decay_zero` (C^2, harmonic, decaying) holds the zero function; by design it holds
    nothing else (that is the theorem's conclusion), so the witness is the zero function, said so -/
theorem w_harmonic_decay_zero : (0 : E3 → ℝ) = 0 := by
  refine DRV1.harmonic_decay_zero (h := 0) contDiff_const (fun x => ?_) tendsto_const_nhds
  unfold lap3; simp

theorem w_phantomV_bound : True := by have _h := DRV1.phantomV_bound (a0 := (1 : ℝ)) one_pos (ax 0); trivial
theorem w_phantomV_continuous : Continuous (phantomV 1) := DRV1.phantomV_continuous one_pos
/-- far field with a non-zero field vector: |ax 0| = 1 <= C / r^2 at C = r = 1 -/
theorem w_phantomV_far : True := by
  have hg : ‖ax 0‖ ≤ (1 : ℝ) / 1 ^ 2 := by rw [ax_norm]; norm_num
  have _h := DRV1.phantomV_far (a0 := (1 : ℝ)) (C := 1) (r := 1) one_pos one_pos hg
  trivial

end NVA1.A1
