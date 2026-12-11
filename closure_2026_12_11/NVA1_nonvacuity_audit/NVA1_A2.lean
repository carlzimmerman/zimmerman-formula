import DRV1.Split
import DRV1.Disc
import DRV1.Spine
import DRV1.BiPotential
import Mathlib.Analysis.Calculus.Darboux

/-!
# NVA1 part A2 — non-vacuity witnesses for the 55 names of part A2

Lane NVA1 (criteria FROZEN_CRITERIA.md).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

For every listed theorem with hypotheses, a named theorem below applies it to explicit arguments that meet every
hypothesis at once (PARAMETERS ONLY: numeric instances; WITNESSED: explicit non-trivial functions, fields, sets and
structure models). Classes quantified over are shown to hold a non-zero element (`nontriv_*`).

Finding (Background): `empty_bg_matter_lambda` proves that `DRV1.Background G H0 X` has no member with positive
baryon density n(0) > 0, 1 + X > 0 and rho_L >= 0 (the structure asks a(t) > 0 for every real t, which a
matter-containing expanding or contracting Friedmann solution cannot meet). The class is still non-empty and holds
matter: `bgStatic` (static, n = 1, rho_L = -(1 + X)) and the record's de Sitter member (`Background.exists_bg`, n = 0).
-/

open Filter Topology MeasureTheory Metric Set

namespace NVA1.A2

open DRV1

/-! ## Phantom -/

theorem w_phantom_point_nonneg : 0 ≤ (nuB 1 - 1) * 1 := DRV1.phantom_point_nonneg one_pos zero_le_one

theorem w_nuB_gt_ynuDeriv : ynuDeriv 1 < nuB 1 := DRV1.nuB_gt_ynuDeriv one_pos

/-- uniform sphere: M(s) = s^3, rho = 3/(4 pi), at r = 1 (G = a0 = 1) -/
theorem w_phantom_density :
    HasDerivAt (fun s => (nuB (1 * (fun s : ℝ => s ^ 3) s / (s ^ 2 * 1)) - 1) * (fun s : ℝ => s ^ 3) s)
      (4 * Real.pi * 1 ^ 2 * rhoPh 1 1 1 (3 / (4 * Real.pi)) (1 * (fun s : ℝ => s ^ 3) 1 / (1 ^ 2 * 1))) 1 := by
  have hpi := Real.pi_pos
  refine DRV1.phantom_density (G := 1) (a0 := 1) (r := 1) (ρ := 3 / (4 * Real.pi)) (M := fun s => s ^ 3)
    one_pos one_pos one_pos ?_ (by norm_num)
  have h := hasDerivAt_pow 3 (1 : ℝ)
  refine h.congr_deriv ?_
  field_simp
  norm_num

theorem w_phantom_density_nonneg : 0 ≤ rhoPh 1 1 1 1 1 :=
  DRV1.phantom_density_nonneg one_pos one_pos one_pos one_pos zero_le_one

/-! ## Lensing -/

theorem w_lensing_equals_dynamics : ((1 : ℝ) + 1) / 2 = 1 := DRV1.lensing_equals_dynamics rfl

theorem w_lensing_accel_is_law : (nuB (1 / 1) * 1 + nuB (1 / 1) * 1) / 2 = nuB (1 / 1) * 1 :=
  DRV1.lensing_accel_is_law (dΨ := nuB (1 / 1) * 1) (dΦ := nuB (1 / 1) * 1) (gN := 1) (a0 := 1) rfl rfl

theorem w_lensing_mass :
    (1 : ℝ) ^ 2 * (nuB (1 * 1 / 1 ^ 2 / 1) * (1 * 1 / 1 ^ 2)) / 1 = 1 + (nuB (1 * 1 / 1 ^ 2 / 1) - 1) * 1 :=
  DRV1.lensing_mass (G := 1) (M := 1) (r := 1) (a0 := 1) one_pos one_pos

theorem w_null_cone_conformal : (2 : ℝ) ^ 2 * 0 = 0 ↔ (0 : ℝ) = 0 :=
  DRV1.null_cone_conformal (Ω := 2) (q := 0) two_ne_zero

/-! ## Solar -/

theorem w_newton_relative :
    0 ≤ (nuB (1 / 1) * 1 - 1) / 1 ∧ (nuB (1 / 1) * 1 - 1) / 1 ≤ (1 : ℝ) / 1 :=
  DRV1.newton_relative (a0 := 1) (gN := 1) one_pos one_pos

theorem w_screened_inside : gScreened 2 1 1 5 = 5 := DRV1.screened_inside (by norm_num)

theorem w_screened_outside : gScreened 1 1 2 5 = nuB (5 / 1) * 5 := DRV1.screened_outside (by norm_num)

theorem w_alpha1_clock : alpha1FJ 1 (-1) (3 - 1) = -4 * 3 := DRV1.alpha1_clock 1 3 one_ne_zero

theorem w_alpha2_clock : alpha2FJ 1 1 (-1) (3 - 1) = alpha2closed 3 1 :=
  DRV1.alpha2_clock 1 3 1 one_ne_zero one_ne_zero (by norm_num)

/-- the zero locus is non-empty: c14 = 1/3, c2 = 1 meets c2 (1 - 2 c14) = c14, so alpha2 = 0 there -/
theorem w_alpha2_zero_locus : alpha2closed (1 / 3) 1 = 0 :=
  (DRV1.alpha2_zero_locus (1 / 3) 1 (by norm_num) one_ne_zero (by norm_num)).2 (by norm_num)

/-! ## Hierarchy -/

/-- a trajectory with moment l = 2 frozen at zero and every other moment moving: M t n = (n - 2) t -/
noncomputable def hierM : ℝ → ℕ → ℝ := fun t n => ((n : ℝ) - 2) * t

theorem w_cold_moments_stay_zero : ∀ t, hierM t 2 = 0 := by
  refine DRV1.cold_moments_stay_zero 1 5 hierM 2 (fun t => ?_) (by simp [hierM])
  rw [DRV1.cold_moments_frozen]
  have : (fun s => hierM s 2) = fun _ => (0 : ℝ) := by funext s; simp [hierM]
  rw [this]; exact hasDerivAt_const t 0

theorem nontriv_hierM : hierM 1 3 ≠ 0 := by norm_num [hierM]

/-! ## P14Screen (structure) -/

/-- a model of P14 (L* = 1); the record has others (`FPC1.screen`, `CHAIN_CLOSE` `screen`) -/
def screen1 : P14Screen := ⟨1, one_pos⟩

theorem w_P14_newton_inside : screen1.field 1 (1 / 2) 3 = 3 := screen1.newton_inside (by norm_num [screen1])

theorem w_P14_law_outside : screen1.field 1 2 3 = nuB (3 / 1) * 3 := screen1.law_outside (by norm_num [screen1])

theorem w_P14_excess_outside : 0 ≤ screen1.field 1 2 3 - 3 ∧ screen1.field 1 2 3 - 3 ≤ 1 :=
  screen1.excess_outside one_pos (by norm_num) (by norm_num [screen1])

theorem w_P14_jump : screen1.field 1 screen1.Lstar 3 - 3 = (nuB (3 / 1) - 1) * 3 ∧ 0 < (nuB (3 / 1) - 1) * 3 :=
  screen1.jump one_pos (by norm_num)

/-! ## P16Joint (structure) -/

/-- a model of P16: S r = 1 - exp(-max r 0) (as the record's `jointInst` in FPC1_A5), with a non-constant H(z) = 1 + z^2 -/
noncomputable def joint1 : P16Joint where
  vstar0 := 1
  H0 := 1
  Hz := fun z => 1 + z ^ 2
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

/-- the model's shape is not constant: S 0 = 0 < S 1 -/
theorem nontriv_joint1 : joint1.S 0 = 0 ∧ 0 < joint1.S 1 := by
  refine ⟨joint1.S_zero, ?_⟩
  show 0 < 1 - Real.exp (-(max (1 : ℝ) 0))
  have : Real.exp (-(max (1 : ℝ) 0)) < 1 := by
    have h := Real.exp_lt_exp.2 (show -(max (1 : ℝ) 0) < 0 by simp)
    rwa [Real.exp_zero] at h
  linarith

theorem w_P16_join : joint1.outer 2 (fun r => r) joint1.R3 = joint1.R3 := joint1.join 2 (fun r => r)

theorem w_P16_continuous_at_R3 :
    ContinuousAt (fun r => if r ≤ joint1.R3 then (fun r : ℝ => r) r else joint1.outer 2 (fun r => r) r) joint1.R3 :=
  joint1.continuous_at_R3 2 (fun r => r) continuousAt_id

theorem w_P16_monotone_slow :
    Monotone (fun r => if r ≤ joint1.R3 then (fun r : ℝ => r) r else joint1.outer 2 (fun r => r) r) :=
  joint1.monotone_slow 2 (fun r => r) monotone_id (by show (1 : ℝ) ≤ 2; norm_num)

theorem w_P16_total_slow : Tendsto (joint1.outer 2 (fun r => r)) atTop (𝓝 2) := joint1.total_slow 2 (fun r => r)

theorem w_P16_total_fast : Tendsto (fun r => 2 * joint1.S r) atTop (𝓝 2) := joint1.total_fast 2

theorem w_P16_lensing_inside :
    1 + (if True then (if (1 / 2 : ℝ) ≤ joint1.R3 then (fun _ => (nuB 1 - 1) * 1) (1 / 2 : ℝ)
      else joint1.outer 2 (fun _ => (nuB 1 - 1) * 1) (1 / 2)) else 2 * joint1.S (1 / 2)) = nuB 1 * 1 :=
  joint1.lensing_inside 2 1 1 (by show (1 / 2 : ℝ) ≤ 1; norm_num)

theorem w_P16_vstar_falls : joint1.vstar 1 ≤ joint1.vstar 0 :=
  joint1.vstar_falls (by show (0 : ℝ) < 1; norm_num) (by show (0 : ℝ) < 1; norm_num)
    (by show (0 : ℝ) < 1 + 0 ^ 2; norm_num) (by show (1 : ℝ) + 0 ^ 2 ≤ 1 + 1 ^ 2; norm_num)

/-! ## Background (structure in Spine.lean) -/

/-- a static member WITH matter: a = 1, H = 0, n = 1, rho_L = -(1 + X) -/
noncomputable def bgStatic (G H0 X : ℝ) : Background G H0 X where
  a := fun _ => 1
  a' := fun _ => 0
  H := fun _ => 0
  n := fun _ => 1
  n' := fun _ => 0
  ρL := -(1 + X)
  a_pos := fun _ => one_pos
  da := fun t => hasDerivAt_const t 1
  dn := fun t => hasDerivAt_const t 1
  conserved := fun _ => by ring
  friedmann := fun _ => by ring
  hubble := fun _ => by simp
  a_zero := rfl

theorem nontriv_bgStatic : (bgStatic 1 1 (541 / 100)).n 0 = 1 := rfl

theorem w_bg_dust : ∀ t, (bgStatic 1 1 (541 / 100)).n t =
    (bgStatic 1 1 (541 / 100)).n 0 / (bgStatic 1 1 (541 / 100)).a t ^ 3 :=
  fun t => (bgStatic 1 1 (541 / 100)).dust t

theorem w_bg_expansion : ∀ t, (bgStatic 1 1 (541 / 100)).H t ^ 2 / 1 ^ 2 =
    (1 + 541 / 100) * ((bgStatic 1 1 (541 / 100)).n 0 / rhoCrit 1 1) / (bgStatic 1 1 (541 / 100)).a t ^ 3 +
      (bgStatic 1 1 (541 / 100)).ρL / rhoCrit 1 1 :=
  fun t => (bgStatic 1 1 (541 / 100)).expansion one_pos one_pos t

theorem w_bg_exists : Nonempty (Background 1 1 (541 / 100)) := Background.exists_bg (ρL := 1) one_pos one_pos

/-- FINDING: no member of `Background G H0 X` has positive baryon density, 1 + X > 0 and rho_L >= 0. The structure
asks a(t) > 0 for every real t; with matter and rho_L >= 0, (a')^2 a >= c > 0, a' never vanishes, keeps one sign
(Darboux), and a reaches 0 in finite time in the past (a' > 0) or the future (a' < 0). -/
theorem empty_bg_matter_lambda {G H0 X : ℝ} (B : Background G H0 X) (hG : 0 < G) (hX : 0 < 1 + X)
    (hn : 0 < B.n 0) (hρ : 0 ≤ B.ρL) : False := by
  have hpi := Real.pi_pos
  set c := 8 * Real.pi * G / 3 * (1 + X) * B.n 0 with hc
  have hc0 : 0 < c := by positivity
  have key : ∀ t, c ≤ B.a' t ^ 2 * B.a t := by
    intro t
    have ha := B.a_pos t
    have hF := B.friedmann t
    rw [B.hubble t, B.dust t] at hF
    have e : B.a' t ^ 2 * B.a t = (B.a' t / B.a t) ^ 2 * B.a t ^ 3 := by field_simp
    have e2 : (B.a' t / B.a t) ^ 2 * B.a t ^ 3 = c + 8 * Real.pi * G / 3 * B.ρL * B.a t ^ 3 := by
      rw [hF]; field_simp; ring
    have : 0 ≤ 8 * Real.pi * G / 3 * B.ρL * B.a t ^ 3 := by have := ha.le; positivity
    rw [e, e2]; linarith
  have hne : ∀ t ∈ (univ : Set ℝ), B.a' t ≠ 0 := by
    intro t _ h0
    have := key t; rw [h0] at this; simp at this; linarith
  set T : ℝ := 1 + 1 / c with hT
  have hT1 : 1 ≤ T := by have : 0 < 1 / c := by positivity
                         linarith
  have hT0 : 0 < T := by linarith
  have hTc : 1 / T ^ 2 ≤ c := by
    rw [div_le_iff₀ (by positivity)]
    have : 1 / c ≤ T := by linarith
    have h2 : 1 ≤ c * T := by rw [div_le_iff₀ hc0] at this; linarith
    nlinarith
  have hcont : Continuous B.a := continuous_iff_continuousAt.2 fun t => (B.da t).continuousAt
  rcases hasDerivWithinAt_forall_lt_or_forall_gt_of_forall_ne convex_univ
    (fun t _ => (B.da t).hasDerivWithinAt) hne with hneg | hpos
  · -- a' < 0: a decreases; on [0, T] a <= 1 and a reaches 0
    have hanti := strictAnti_of_hasDerivAt_neg B.da (fun t => hneg t (mem_univ t))
    obtain ⟨ξ, hξ, hslope⟩ := exists_hasDerivAt_eq_slope B.a B.a' hT0 hcont.continuousOn
      (fun t _ => B.da t)
    have haξ : B.a ξ ≤ 1 := by rw [← B.a_zero]; exact hanti.antitone hξ.1.le
    have hk := key ξ
    have haξ0 := B.a_pos ξ
    have haT := B.a_pos T
    have hd : B.a' ξ < 0 := hneg ξ (mem_univ ξ)
    rw [B.a_zero, sub_zero] at hslope
    have hgt : -(1 / T) < B.a' ξ := by
      rw [hslope, neg_lt, ← neg_div, div_lt_div_iff_of_pos_right hT0]; linarith
    have h1 : B.a' ξ ^ 2 < 1 / T ^ 2 := by
      have : B.a' ξ ^ 2 < (1 / T) ^ 2 := by nlinarith
      simpa [div_pow] using this
    have h2 : B.a' ξ ^ 2 * B.a ξ ≤ B.a' ξ ^ 2 := by
      have := sq_nonneg (B.a' ξ); nlinarith
    linarith
  · -- a' > 0: a increases; on [-T, 0] a <= 1 and a reaches 0
    have hmono := strictMono_of_hasDerivAt_pos B.da (fun t => hpos t (mem_univ t))
    obtain ⟨ξ, hξ, hslope⟩ := exists_hasDerivAt_eq_slope B.a B.a' (neg_lt_zero.2 hT0) hcont.continuousOn
      (fun t _ => B.da t)
    have haξ : B.a ξ ≤ 1 := by rw [← B.a_zero]; exact hmono.monotone hξ.2.le
    have hk := key ξ
    have haξ0 := B.a_pos ξ
    have haT := B.a_pos (-T)
    have hd : 0 < B.a' ξ := hpos ξ (mem_univ ξ)
    rw [B.a_zero, zero_sub, neg_neg] at hslope
    have hlt : B.a' ξ < 1 / T := by
      rw [hslope, div_lt_div_iff_of_pos_right hT0]; linarith
    have h1 : B.a' ξ ^ 2 < 1 / T ^ 2 := by
      have : B.a' ξ ^ 2 < (1 / T) ^ 2 := by nlinarith
      simpa [div_pow] using this
    have h2 : B.a' ξ ^ 2 * B.a ξ ≤ B.a' ξ ^ 2 := by
      have := sq_nonneg (B.a' ξ); nlinarith
    linarith

/-! ## Disc -/

/-- the inverse of the law: y = s^2/(1 + s) has y nu(y) = s (s > 0) -/
theorem ynu_inv {s : ℝ} (hs : 0 < s) : s * s / (1 + s) * nuB (s * s / (1 + s)) = s := by
  have hy : 0 < s * s / (1 + s) := by positivity
  rw [mul_comm, ← mul_comm (s * s / (1 + s)), ynu_eq hy]
  have hsq : Real.sqrt ((s * s / (1 + s)) ^ 2 / 4 + s * s / (1 + s)) = s * (s + 2) / (2 * (1 + s)) := by
    rw [show (s * s / (1 + s)) ^ 2 / 4 + s * s / (1 + s) = (s * (s + 2) / (2 * (1 + s))) ^ 2 by
      field_simp; ring]
    exact Real.sqrt_sq (by positivity)
  rw [hsq]; field_simp; ring

/-- the signed inverse: lawField 1 (t |t|/(1 + |t|)) = t for every t -/
theorem lawField_inv (t : ℝ) : lawField 1 (t * |t| / (1 + |t|)) = t := by
  unfold lawField
  rcases lt_trichotomy t 0 with h | h | h
  · have hs : 0 < -t := by linarith
    have hx : t * |t| / (1 + |t|) = -((-t) * (-t) / (1 + (-t))) := by rw [abs_of_neg h]; ring
    have hy : 0 < (-t) * (-t) / (1 + (-t)) := by positivity
    rw [hx, abs_neg, abs_of_pos hy, div_one, mul_neg, mul_comm, ynu_inv hs, neg_neg]
  · subst h; simp
  · have hx : t * |t| / (1 + |t|) = t * t / (1 + t) := by rw [abs_of_pos h]
    have hy : 0 < t * t / (1 + t) := by positivity
    rw [hx, abs_of_pos hy, div_one, mul_comm, ynu_inv h]

/-- the inverse-law Newtonian profile g_N(t) = t |t|/(1 + |t|) (not zero, not constant) -/
noncomputable def gNinv (t : ℝ) : ℝ := t * |t| / (1 + |t|)

theorem nontriv_gNinv : gNinv 1 = 1 / 2 := by norm_num [gNinv]

theorem w_const_of_same_deriv : ∀ z w : ℝ, z ^ 2 - (z ^ 2 + 1) = w ^ 2 - (w ^ 2 + 1) :=
  DRV1.const_of_same_deriv (fun t => t ^ 2) (fun t => t ^ 2 + 1) (fun t => 2 * t)
    (fun z => by simpa using hasDerivAt_pow 2 z) (fun z => by simpa using (hasDerivAt_pow 2 z).add_const 1)

theorem w_slab_exact : ∀ z, (fun t : ℝ => t) z = lawField 1 (gNinv z) := by
  refine DRV1.slab_exact 1 (fun t => t) gNinv (fun _ => 1) (fun z => hasDerivAt_id z) (fun z => ?_)
    ⟨rfl, by simp [gNinv]⟩
  have : (fun t => lawField 1 (gNinv t)) = fun t => t := funext fun t => lawField_inv t
  rw [this]; exact hasDerivAt_id z

theorem w_cylinder_exact : ∀ R, R ≠ 0 → (fun t : ℝ => t) R = lawField 1 (gNinv R) := by
  refine DRV1.cylinder_exact 1 (fun t => t) gNinv (fun R => 2 * R) (fun R => ?_) (fun R => ?_)
  · exact ((hasDerivAt_id' R).mul (hasDerivAt_id' R)).congr_deriv (by ring)
  · have : (fun t => t * lawField 1 (gNinv t)) = fun t => t * t := funext fun t => by rw [gNinv, lawField_inv]
    rw [this]; exact ((hasDerivAt_id' R).mul (hasDerivAt_id' R)).congr_deriv (by ring)

theorem w_phantom_identity3 : True := by
  have h := DRV1.phantom_identity3 (fun t => 1 + t) (fun t => 1 + 2 * t) (fun t => 1 + 3 * t)
    (fun t => t ^ 2 + t) (fun t => t) (fun t => 3 * t) 1 2 3 1 1 3 1 (by norm_num) (by norm_num) (by norm_num)
    (by simpa using (hasDerivAt_id (0 : ℝ)).const_add 1)
    (by simpa using ((hasDerivAt_id (0 : ℝ)).const_mul 2).const_add 1)
    (by simpa using ((hasDerivAt_id (0 : ℝ)).const_mul 3).const_add 1)
    (((hasDerivAt_pow 2 (0 : ℝ)).add (hasDerivAt_id' 0)).congr_deriv (by norm_num))
    (hasDerivAt_id 0) (by simpa using (hasDerivAt_id (0 : ℝ)).const_mul 3)
  trivial

theorem w_phantom_density3 :
    -(2 * (-4 * Real.pi * 1 * 1) + 1) / (4 * Real.pi * 1) - 1 = (2 - 1) * 1 - 1 / (4 * Real.pi * 1) :=
  DRV1.phantom_density3 1 1 2 (-4 * Real.pi * 1 * 1) 1 (2 * (-4 * Real.pi * 1 * 1) + 1) one_pos rfl rfl

theorem w_phantom_negative_iff : (1 - 1) * 0 - (-1) * (-1) / (4 * Real.pi * 1) < 0 ↔ (-1 : ℝ) < 0 :=
  DRV1.phantom_negative_iff 1 (-1) (-1) one_pos (by norm_num)

/-- QUMOND projection in R^2: K = span e0, u = e0 + e1 (a non-zero curl part e1), g = e0 -/
noncomputable def e2 (i : Fin 2) : EuclideanSpace ℝ (Fin 2) := EuclideanSpace.single i 1

theorem perp_e1 : ∀ w ∈ Submodule.span ℝ {e2 0}, inner ℝ ((e2 0 + e2 1) - e2 0) w = 0 := by
  intro w hw
  obtain ⟨c, rfl⟩ := Submodule.mem_span_singleton.1 hw
  simp [e2, inner_smul_right, EuclideanSpace.inner_single_left]

theorem w_qumond_projection : True := by
  have h := DRV1.qumond_projection (Submodule.span ℝ {e2 0}) (e2 0 + e2 1) (e2 0)
    (Submodule.mem_span_singleton_self _) perp_e1
  trivial

theorem nontriv_qumond_projection : (e2 0 + e2 1) - e2 0 ≠ 0 := by
  intro h
  have := congrArg (fun v : EuclideanSpace ℝ (Fin 2) => v 1) h
  simp [e2] at this

/-! ## Split -/

theorem w_Phi0_log_growth : Tendsto (fun r => Phi0 1 1 r - Real.sqrt 1 * Real.log r) atTop
    (𝓝 (-Real.sqrt 1 + Real.sqrt 1 * Real.log (2 * Real.sqrt (1 / 1)))) :=
  DRV1.Phi0_log_growth one_pos one_pos

noncomputable def xe : E3 := EuclideanSpace.single 0 1

theorem xe_norm : ‖xe‖ = 1 := by simp [xe]

theorem xe_ne : xe ≠ 0 := by intro h; have := xe_norm; rw [h, norm_zero] at this; norm_num at this

theorem w_monopole_gradient : True := by
  have h := DRV1.monopole_gradient (G := 1) (M := 1) (a0 := 1) (by norm_num) one_pos xe_ne xe
  trivial

theorem w_phantomV_lip : True := by
  have h := DRV1.phantomV_lip (a0 := 1) one_pos xe_ne (2 • xe)
  trivial

/-- a non-zero density: rho(y) = max 0 (1 - |y|), continuous, supported in the unit ball, centred -/
noncomputable def rhoB (y : E3) : ℝ := max 0 (1 - ‖y‖)

theorem rhoB_cont : Continuous rhoB := by unfold rhoB; fun_prop

theorem rhoB_supp : tsupport rhoB ⊆ closedBall 0 1 := by
  refine closure_minimal (fun y hy => ?_) isClosed_closedBall
  rw [mem_closedBall, dist_zero_right]
  by_contra h
  push Not at h
  exact hy (by unfold rhoB; exact max_eq_left (by linarith))

theorem rhoB_hcs : HasCompactSupport rhoB :=
  (isCompact_closedBall 0 1).of_isClosed_subset (isClosed_tsupport _) rhoB_supp

theorem rhoB_com : ∫ y, rhoB y • y = 0 := by
  have h := integral_neg_eq_self (fun y : E3 => rhoB y • y) volume
  have e : (fun y : E3 => rhoB (-y) • -y) = fun y => -(rhoB y • y) := by
    funext y; simp [rhoB]
  rw [e, integral_neg] at h
  have h2 : (2 : ℝ) • (∫ y, rhoB y • y) = 0 := by
    rw [two_smul]; nth_rewrite 1 [← h]; exact neg_add_cancel _
  exact (smul_eq_zero.mp h2).resolve_left two_ne_zero

theorem nontriv_rhoB : 0 < ∫ y, rhoB y :=
  Continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero (x := (0 : E3)) rhoB_cont rhoB_hcs
    (fun y => le_max_left _ _) (by simp [rhoB])

noncomputable def x2 : E3 := EuclideanSpace.single 0 2

theorem x2_norm : 2 * (1 : ℝ) ≤ ‖x2‖ := by simp [x2]

theorem w_gN_multipole :
    ‖gN 1 rhoB x2 - gpm 1 (∫ y, rhoB y) x2‖ ≤ 603 * |(1 : ℝ)| * (∫ y, |rhoB y|) * 1 ^ 2 / ‖x2‖ ^ 4 :=
  DRV1.gN_multipole rhoB_cont one_pos rhoB_supp rhoB_com x2_norm

theorem w_phantom_remainder_decay : True := by
  have h := DRV1.phantom_remainder_decay (G := 1) (a0 := 1) rhoB_cont one_pos rhoB_supp rhoB_com one_pos
    (by rw [one_mul]; exact nontriv_rhoB) x2_norm
  trivial

/-- by design the conclusion is u = v; the witness is non-constant: u = v = |x|^2 -/
theorem w_growth_class_unique : (fun x : E3 => ‖x‖ ^ 2) = fun x : E3 => ‖x‖ ^ 2 :=
  DRV1.growth_class_unique (contDiff_norm_sq ℝ) (contDiff_norm_sq ℝ) (fun _ => rfl)
    (by simp only [sub_self]; exact tendsto_const_nhds)

/-! ## BP (BiPotential): fields on R^3 = Fin 3 → ℝ -/

open ELV1.D3 DRV1.BP

theorem pdi_proj (j i : Fin 3) (x : Fin 3 → ℝ) :
    pdi (fun y : Fin 3 → ℝ => y j) i x = (Pi.single i (1 : ℝ) : Fin 3 → ℝ) j := by
  unfold pdi; rw [(hasFDerivAt_apply j x).fderiv]; rfl

theorem gsq_proj0 (x : Fin 3 → ℝ) : gsq (fun y : Fin 3 → ℝ => y 0) x = 1 := by
  simp [gsq, pdi_proj, Pi.single_apply]

theorem cd2_proj (j : Fin 3) : ContDiff ℝ 2 (fun y : Fin 3 → ℝ => y j) := contDiff_apply ℝ ℝ j

/-- a non-zero admissible variation on the unit ball (C^1, compact support inside U) -/
noncomputable def bump : ContDiffBump (0 : Fin 3 → ℝ) := ⟨1 / 4, 1 / 2, by norm_num, by norm_num⟩

theorem nontriv_testU : IsTestU (ball (0 : Fin 3 → ℝ) 1) (bump : (Fin 3 → ℝ) → ℝ) ∧ bump (0 : Fin 3 → ℝ) ≠ 0 := by
  refine ⟨⟨bump.contDiff, bump.hasCompactSupport, ?_⟩, ?_⟩
  · rw [bump.tsupport_eq]; exact closedBall_subset_ball (by norm_num [bump])
  · rw [bump.one_of_mem_closedBall (by simp [bump.rIn_pos.le])]; norm_num

theorem w_bipotential_EL : True := by
  have h := DRV1.BP.bipotential_EL (n := 2) (G := 1) (a0 := 1) one_ne_zero one_ne_zero
    (Q := fun s => s) (Q' := fun _ => 1) (fun s => hasDerivAt_id s) continuous_const
    (ρ := fun _ => 1) (Φ := fun y => y 1) (ψ := fun y => y 0) (U := ball 0 1) (V := univ)
    isOpen_ball isBounded_ball continuousOn_const ((cd2_proj 1).of_le (by norm_num))
    ((cd2_proj 0).of_le (by norm_num)) isOpen_univ (subset_univ _)
    (fun i => (contDiff_pdi (cd2_proj 0) i).contDiffOn)
    (fun i => by
      unfold psiFlux
      exact (((contDiff_pdi (cd2_proj 1) i).sub (contDiff_const.mul (contDiff_pdi (cd2_proj 0) i))).div_const
        _).contDiffOn)
  trivial

theorem w_qumond_EL : True := by
  have h := DRV1.BP.qumond_EL (n := 2) (G := 1) (a0 := 1) (ε := 1) one_ne_zero one_pos one_pos
    (ρ := fun _ => 1) (Φ := fun y => y 1) (ψ := fun y => y 0) (U := ball 0 1) (V := univ)
    isOpen_ball isBounded_ball continuousOn_const ((cd2_proj 1).of_le (by norm_num))
    ((cd2_proj 0).of_le (by norm_num)) isOpen_univ (subset_univ _)
    (fun x _ => by rw [gsq_proj0]; norm_num)
    (fun i => (contDiff_pdi (cd2_proj 0) i).contDiffOn)
    (fun i => by
      have : qumondFlux 1 1 (fun y : Fin 3 → ℝ => y 1) (fun y => y 0) i = fun x =>
          ((Pi.single i (1 : ℝ) : Fin 3 → ℝ) 1 - nuB (Real.sqrt 1 / 1) * (Pi.single i (1 : ℝ) : Fin 3 → ℝ) 0) /
            (4 * Real.pi * 1) := by
        funext x; unfold qumondFlux; rw [gsq_proj0, pdi_proj, pdi_proj]
      rw [this]; exact contDiffOn_const)
  trivial

/-- point-mass fields: g_N(r) = 1/r^2, g = nu(g_N) g_N (a0 = 1) -/
theorem w_spherical_qumond_law : ∀ r : ℝ, 0 < r →
    (nuB ((1 / r ^ 2) / 1) * (1 / r ^ 2)) ^ 2 / (1 + nuB ((1 / r ^ 2) / 1) * (1 / r ^ 2)) = 1 / r ^ 2 := by
  refine DRV1.BP.spherical_qumond_law (g := fun r => nuB ((1 / r ^ 2) / 1) * (1 / r ^ 2))
    (gN := fun r => 1 / r ^ 2) one_pos (fun r _ => ?_) ?_ (fun r hr => by positivity)
  · have : (fun s : ℝ => s ^ 2 * ((fun r => nuB ((1 / r ^ 2) / 1) * (1 / r ^ 2)) s -
        nuB ((fun r : ℝ => 1 / r ^ 2) s / 1) * (fun r : ℝ => 1 / r ^ 2) s)) = fun _ => 0 := by
      funext s; simp
    rw [this]; exact hasDerivAt_const r 0
  · simp only [sub_self, mul_zero]; exact tendsto_const_nhds

end NVA1.A2
