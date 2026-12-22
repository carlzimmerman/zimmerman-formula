/-
NWT1N_MUTATE: the certificate unchanged, followed by seventeen altered statements (names ending in _alt, original proofs)
that must EACH fail by itself. The certificate: the response bound and its best constant, integrals included.
Proved here, from the representation (3) of the note on (Theorem 1, Steps 3 and 4), for any positive finite spectrum of
oscillators, discrete or continuous, driven at omega + i eta with any switch-on rate eta > 0:
 `band_average`    inequality (2) as printed: the weighted average of the in-phase response over the band is at most
                   2 (total weight)/W0^2;
 `response_bound`  an in-phase response of at least C at every |omega| <= W0 forces C <= 2 (total weight)/W0^2;
 `sharp`           no constant below 2 will do;
 `gap_bound`       with nothing absorbed below W0 the static response is at most (total weight)/W0^2.
The band variable is x = cos theta (`to_angle`), so the weight (2/pi) sqrt(1-x^2) dx on [-1,1] is (1/pi) sin^2 theta dtheta on [0, 2 pi].
Also: the density form, its reading in times, and the uniform globe's Love numbers.
Not proved here (by hand in the note): the f-sum rule from the kick, the positive spectrum from passivity (Nevanlinna),
the passage from response to density beyond its algebra, and every premise about the medium.
Build: cd fable_independent_2026/lean_2026 && lake env lean <path to this file>
-/
import Mathlib

namespace NWT1N
open Complex MeasureTheory intervalIntegral Metric
open scoped ComplexConjugate

/-- 1 - 2 q cos θ + q² factors on the unit circle -/
theorem den_eq (q : ℂ) (θ : ℝ) :
    1 - 2*q*(Real.cos θ : ℂ) + q^2 = (1 - q*cexp (θ*I)) * (1 - q*cexp (-(θ*I))) := by
  have h1 : cexp (θ*I) * cexp (-(θ*I)) = 1 := by rw [← Complex.exp_add]; simp
  have h2 : (Real.cos θ : ℂ) = (cexp (θ*I) + cexp (-(θ*I)))/2 := by
    rw [Complex.ofReal_cos, Complex.cos, neg_mul]
  rw [h2]; linear_combination (-(q^2)) * h1

theorem one_sub_ne {q u : ℂ} (hq : ‖q‖ < 1) (hu : ‖u‖ ≤ 1) : 1 - q*u ≠ 0 := by
  intro h
  have e : q*u = 1 := by linear_combination -h
  have e2 := congrArg norm e
  rw [norm_mul, norm_one] at e2
  have := mul_le_mul_of_nonneg_left hu (norm_nonneg q)
  linarith

theorem den_ne {q : ℂ} (hq : ‖q‖ < 1) (θ : ℝ) : 1 - 2*q*(Real.cos θ : ℂ) + q^2 ≠ 0 := by
  rw [den_eq]
  refine mul_ne_zero (one_sub_ne hq (Complex.norm_exp_ofReal_mul_I θ).le) (one_sub_ne hq ?_)
  have := Complex.norm_exp_ofReal_mul_I (-θ)
  rw [Complex.ofReal_neg, neg_mul] at this
  exact this.le

theorem sq_ne {q : ℂ} (hq : ‖q‖ < 1) : 1 - q^2 ≠ 0 := by
  have := one_sub_ne hq hq.le
  rwa [pow_two]

/-- Cauchy's formula on the unit circle gives the Poisson integral for complex |q| < 1 -/
theorem poisson {q : ℂ} (hq : ‖q‖ < 1) :
    ∫ θ in (0:ℝ)..(2*Real.pi), (1 - 2*q*(Real.cos θ : ℂ) + q^2)⁻¹ = 2*Real.pi/(1-q^2) := by
  have hf : DiffContOnCl ℂ (fun z => (1 - q*z)⁻¹) (ball (0:ℂ) 1) := by
    apply DifferentiableOn.diffContOnCl
    rw [closure_ball _ one_ne_zero]
    intro z hz
    have hz1 : ‖z‖ ≤ 1 := by simpa using hz
    have d : DifferentiableAt ℂ (fun z => 1 - q*z) z := by fun_prop
    exact (d.fun_inv (one_sub_ne hq hz1)).differentiableWithinAt
  have hw : q ∈ ball (0:ℂ) 1 := by simpa using hq
  have h := hf.circleIntegral_sub_inv_smul hw
  have hint : ∀ θ : ℝ, deriv (circleMap 0 1) θ • ((circleMap 0 1 θ - q)⁻¹ • (1 - q*circleMap 0 1 θ)⁻¹)
      = I * (1 - 2*q*(Real.cos θ:ℂ) + q^2)⁻¹ := by
    intro θ
    have h1 : cexp (θ*I) * cexp (-(θ*I)) = 1 := by rw [← Complex.exp_add]; simp
    have e0 : cexp (θ*I) ≠ 0 := Complex.exp_ne_zero _
    have hd := den_ne hq θ
    rw [den_eq] at hd ⊢
    have a := left_ne_zero_of_mul hd
    have b := right_ne_zero_of_mul hd
    have c : cexp (θ*I) - q = cexp (θ*I) * (1 - q*cexp (-(θ*I))) := by linear_combination q*h1
    rw [deriv_circleMap]
    simp only [circleMap, zero_add, Complex.ofReal_one, one_mul, smul_eq_mul]
    rw [c]; field_simp
  rw [circleIntegral] at h
  rw [intervalIntegral.integral_congr (g := fun θ : ℝ => I * (1 - 2*q*(Real.cos θ:ℂ) + q^2)⁻¹) (fun θ _ => hint θ),
    intervalIntegral.integral_const_mul, smul_eq_mul] at h
  have hI : I ≠ 0 := I_ne_zero
  apply mul_left_cancel₀ hI
  rw [h, pow_two]; ring


theorem cos_int : ∫ θ in (0:ℝ)..(2*Real.pi), (Real.cos θ : ℂ) = 0 := by
  rw [intervalIntegral.integral_ofReal, integral_cos]; simp

theorem den_cont {q : ℂ} (hq : ‖q‖ < 1) : Continuous fun θ : ℝ => (1 - 2*q*(Real.cos θ : ℂ) + q^2)⁻¹ := by
  refine Continuous.inv₀ ?_ (den_ne hq)
  exact (continuous_const.sub (continuous_const.mul (Complex.continuous_ofReal.comp Real.continuous_cos))).add continuous_const

theorem split {q : ℂ} (h0 : q ≠ 0) (hq : ‖q‖ < 1) (θ : ℝ) :
    (Real.sin θ : ℂ)^2 / ((q + q⁻¹)/2 - (Real.cos θ : ℂ))
      = ((Real.cos θ : ℂ) + (q + q⁻¹)/2) - (1-q^2)^2/(2*q) * (1 - 2*q*(Real.cos θ:ℂ) + q^2)⁻¹ := by
  have hd := den_ne hq θ
  have hs : (Real.sin θ : ℂ)^2 = 1 - (Real.cos θ : ℂ)^2 := by
    have h := congrArg (fun x : ℝ => (x:ℂ)) (Real.sin_sq_add_cos_sq θ)
    push_cast at h ⊢; linear_combination h
  have hz : (q + q⁻¹)/2 - (Real.cos θ:ℂ) = (1 - 2*q*(Real.cos θ:ℂ) + q^2)/(2*q) := by field_simp; ring
  have key : ((Real.cos θ : ℂ) + (q + q⁻¹)/2 - (1-q^2)^2/(2*q) * (1 - 2*q*(Real.cos θ:ℂ) + q^2)⁻¹) * (1 - 2*q*(Real.cos θ:ℂ) + q^2)
      = ((Real.cos θ : ℂ) + (q + q⁻¹)/2) * (1 - 2*q*(Real.cos θ:ℂ) + q^2) - (1-q^2)^2/(2*q) := by
    rw [sub_mul, mul_assoc ((1-q^2)^2/(2*q)), inv_mul_cancel₀ hd, mul_one]
  rw [hz, hs, div_div_eq_mul_div, div_eq_iff hd, key]
  field_simp; ring

/-- the semicircle transform: with q + 1/q = 2Z, |q| < 1, the weighted average of 1/(Z - x) is 2q (here times pi) -/
theorem semicircle {q : ℂ} (h0 : q ≠ 0) (hq : ‖q‖ < 1) :
    ∫ θ in (0:ℝ)..(2*Real.pi), (Real.sin θ : ℂ)^2 / ((q + q⁻¹)/2 - (Real.cos θ : ℂ)) = 2*Real.pi*q := by
  have hq2 := sq_ne hq
  have c1 : Continuous fun θ : ℝ => (Real.cos θ : ℂ) := Complex.continuous_ofReal.comp Real.continuous_cos
  have i1 : IntervalIntegrable (fun θ : ℝ => (Real.cos θ : ℂ)) volume 0 (2*Real.pi) := c1.intervalIntegrable _ _
  have i2 : IntervalIntegrable (fun _ : ℝ => (q + q⁻¹)/2) volume 0 (2*Real.pi) := continuous_const.intervalIntegrable _ _
  have i3 : IntervalIntegrable (fun θ : ℝ => (1-q^2)^2/(2*q) * (1 - 2*q*(Real.cos θ:ℂ) + q^2)⁻¹) volume 0 (2*Real.pi) :=
    (continuous_const.mul (den_cont hq)).intervalIntegrable _ _
  rw [intervalIntegral.integral_congr (g := fun θ : ℝ => ((Real.cos θ : ℂ) + (q + q⁻¹)/2) - (1-q^2)^2/(2*q) * (1 - 2*q*(Real.cos θ:ℂ) + q^2)⁻¹)
      (fun θ _ => split h0 hq θ),
    intervalIntegral.integral_sub (i1.add i2) i3, intervalIntegral.integral_add i1 i2,
    intervalIntegral.integral_const_mul, poisson hq, cos_int, intervalIntegral.integral_const]
  simp only [sub_zero, zero_add, Complex.real_smul]
  push_cast; field_simp; ring

/-- one oscillator at frequency s (in units of the band edge), switch-on rate h: the band integral is 2 pi Re q / s -/
theorem mode_integral {q : ℂ} (h0 : q ≠ 0) (hq : ‖q‖ < 1) {s h : ℝ} (hs : s ≠ 0) (hh : h ≠ 0)
    (hZ : (q + q⁻¹)/2 = (s:ℂ) - h*I) :
    ∫ θ in (0:ℝ)..(2*Real.pi), (Real.sin θ : ℂ)^2 / ((s:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2) = ((2*Real.pi*(q.re/s) : ℝ) : ℂ) := by
  have hs' : (s:ℂ) ≠ 0 := by exact_mod_cast hs
  have k0 : -conj q ≠ 0 := neg_ne_zero.mpr ((map_ne_zero _).mpr h0)
  have k1 : ‖-conj q‖ < 1 := by rw [norm_neg, Complex.norm_conj]; exact hq
  have hZ' : (-conj q + (-conj q)⁻¹)/2 = -((s:ℂ) + h*I) := by
    have := congrArg conj hZ
    simp only [map_div₀, map_add, map_inv₀, map_sub, map_mul, Complex.conj_ofReal, Complex.conj_I, map_ofNat] at this
    rw [inv_neg]; linear_combination -this
  have im1 : ∀ θ : ℝ, (s:ℂ) - h*I - (Real.cos θ : ℂ) ≠ 0 := by
    intro θ e; have := congrArg Complex.im e; simp at this; exact hh this
  have im2 : ∀ θ : ℝ, -((s:ℂ) + h*I) - (Real.cos θ : ℂ) ≠ 0 := by
    intro θ e; have := congrArg Complex.im e; simp at this; exact hh this
  have pf : ∀ θ : ℝ, (Real.sin θ : ℂ)^2 / ((s:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2)
      = 1/(2*s) * ((Real.sin θ : ℂ)^2 / ((q + q⁻¹)/2 - (Real.cos θ : ℂ))) - 1/(2*s) * ((Real.sin θ : ℂ)^2 / ((-conj q + (-conj q)⁻¹)/2 - (Real.cos θ : ℂ))) := by
    intro θ
    rw [hZ, hZ']
    have a := im1 θ; have b := im2 θ
    have e : (s:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2 = -(((s:ℂ) - h*I - (Real.cos θ : ℂ)) * (-((s:ℂ) + h*I) - (Real.cos θ : ℂ))) := by ring
    rw [e]
    generalize hA : (s:ℂ) - h*I - (Real.cos θ : ℂ) = A at a ⊢
    generalize hB : -((s:ℂ) + h*I) - (Real.cos θ : ℂ) = B at b ⊢
    have hAB : A - B = 2*s := by rw [← hA, ← hB]; ring
    have : (Real.sin θ : ℂ)^2 / -(A*B) = 1/(2*s) * ((Real.sin θ : ℂ)^2 * (B - A)/(A*B)) := by
      rw [show B - A = -(2*(s:ℂ)) by linear_combination -hAB]; field_simp
    rw [this]; field_simp
  have cs : Continuous fun θ : ℝ => (Real.sin θ : ℂ)^2 := (Complex.continuous_ofReal.comp Real.continuous_sin).pow 2
  have cc : Continuous fun θ : ℝ => (Real.cos θ : ℂ) := Complex.continuous_ofReal.comp Real.continuous_cos
  have j1 : IntervalIntegrable (fun θ : ℝ => 1/(2*(s:ℂ)) * ((Real.sin θ : ℂ)^2 / ((q + q⁻¹)/2 - (Real.cos θ : ℂ)))) volume 0 (2*Real.pi) :=
    (continuous_const.mul (cs.div (continuous_const.sub cc) (by rw [hZ]; exact im1))).intervalIntegrable _ _
  have j2 : IntervalIntegrable (fun θ : ℝ => 1/(2*(s:ℂ)) * ((Real.sin θ : ℂ)^2 / ((-conj q + (-conj q)⁻¹)/2 - (Real.cos θ : ℂ)))) volume 0 (2*Real.pi) :=
    (continuous_const.mul (cs.div (continuous_const.sub cc) (by rw [hZ']; exact im2))).intervalIntegrable _ _
  rw [intervalIntegral.integral_congr (fun θ _ => pf θ), intervalIntegral.integral_sub j1 j2, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul, semicircle h0 hq, semicircle k0 k1]
  have hre : q + conj q = ((2*q.re : ℝ) : ℂ) := Complex.add_conj q
  have : 1/(2*(s:ℂ)) * (2*Real.pi*q) - 1/(2*s) * (2*Real.pi*(-conj q)) = Real.pi/s * (q + conj q) := by field_simp; ring
  rw [this, hre]; push_cast; field_simp


/-- off the real axis Z = (q + 1/q)/2 has a root with |q| < 1 -/
theorem exists_root {Z : ℂ} (hZ : Z.im ≠ 0) : ∃ q : ℂ, q ≠ 0 ∧ ‖q‖ < 1 ∧ (q + q⁻¹)/2 = Z := by
  obtain ⟨w, hw⟩ := IsAlgClosed.exists_eq_mul_self (Z^2 - 1)
  have hp : (Z + w)*(Z - w) = 1 := by linear_combination hw
  have a0 : Z + w ≠ 0 := left_ne_zero_of_mul_eq_one hp
  have b0 : Z - w ≠ 0 := right_ne_zero_of_mul_eq_one hp
  have i1 : (Z+w)⁻¹ = Z - w := inv_eq_of_mul_eq_one_right hp
  have i2 : (Z-w)⁻¹ = Z + w := inv_eq_of_mul_eq_one_left hp
  have hn : ‖Z+w‖ * ‖Z-w‖ = 1 := by rw [← norm_mul, hp, norm_one]
  rcases lt_trichotomy ‖Z+w‖ 1 with h | h | h
  · exact ⟨Z+w, a0, h, by rw [i1]; ring⟩
  · exfalso
    have e : Z - w = conj (Z+w) := by rw [← i1]; exact Complex.inv_eq_conj h
    have r := congrArg Complex.im e
    simp at r
    exact hZ (by linarith)
  · exact ⟨Z-w, b0, by nlinarith [norm_nonneg (Z-w)], by rw [i2]; ring⟩

/-- real part of (q + 1/q)/2 -/
theorem re_half {q : ℂ} (h0 : q ≠ 0) : ((q + q⁻¹)/2).re = q.re * (1 + ‖q‖^2) / (2*‖q‖^2) := by
  have hn : ‖q‖^2 ≠ 0 := pow_ne_zero 2 (norm_ne_zero_iff.mpr h0)
  have : (q⁻¹).re = q.re/‖q‖^2 := by rw [Complex.inv_re, Complex.normSq_eq_norm_sq]
  have h2 : ((q + q⁻¹)/2).re = (q.re + (q⁻¹).re)/2 := by simp
  rw [h2, this]; field_simp; ring

/-- the kernel: twice Re q over s is 4 b^2/(1+b^2), strictly between 0 and 2 -/
theorem kernel_value {q : ℂ} {s : ℝ} (h0 : q ≠ 0) (hs : s ≠ 0) (h : ((q + q⁻¹)/2).re = s) :
    2*q.re/s = 4*‖q‖^2/(1+‖q‖^2) := by
  have hn : ‖q‖^2 ≠ 0 := pow_ne_zero 2 (norm_ne_zero_iff.mpr h0)
  have h1 : (1:ℝ) + ‖q‖^2 ≠ 0 := by positivity
  rw [re_half h0] at h
  have hr : q.re ≠ 0 := by rintro hr; rw [hr] at h; simp at h; exact hs h.symm
  rw [← h]; field_simp; ring

theorem kernel_range {b : ℝ} (h0 : 0 < b) (h1 : b < 1) : 0 < 4*b^2/(1+b^2) ∧ 4*b^2/(1+b^2) < 2 := by
  refine ⟨by positivity, ?_⟩
  rw [div_lt_iff₀ (by positivity)]; nlinarith

/-- from response to density: S = rho D, chi(0) = nu1 D/G4 with G4 = 4 pi G and D = integral of |grad f|^2 -/
theorem density_form {rho nu1 D W eps G4 : ℝ} (hD : 0 < D) (hW : 0 < W) (hG : 0 < G4)
    (h : (1 - eps) * (nu1 * D / G4) ≤ 2 * (rho * D) / W^2) : (1 - eps) * nu1 * W^2 / (2 * G4) ≤ rho := by
  rw [le_div_iff₀ (by positivity)] at h
  rw [div_le_iff₀ (by positivity)]
  have e : (1 - eps) * (nu1 * D / G4) * W^2 = ((1 - eps) * nu1 * W^2 / G4) * D := by ring
  rw [e] at h
  have h2 : (1 - eps) * nu1 * W^2 / G4 ≤ 2 * rho := le_of_mul_le_mul_right (by linarith) hD
  rw [div_le_iff₀ hG] at h2; linarith

/-- the same in times: tg = 1/sqrt(G4 rho0) of a reference density rho0, tx = 1/W -/
theorem time_reading {nu1 eps G4 rho0 tg tx : ℝ} (hG : 0 < G4) (hr : 0 < rho0) (hx : 0 < tx) (hg : tg^2 = 1/(G4*rho0)) :
    (1 - eps) * nu1 * (1/tx)^2 / (2 * G4) / rho0 = (1 - eps) * nu1 / 2 * (tg/tx)^2 := by
  rw [div_pow tg, hg]; field_simp

/-- uniform self-gravitating globe (units pi G rho = R = 1): S/w^2 with Kelvin's frequency gives the Love number 3/(2(l-1)) -/
theorem globe {l : ℝ} (hl : 1 < l) : 4 * (l / (8/3 * (l*(l-1)/(2*l+1)))) / (2*l+1) = 3/(2*(l-1)) := by
  have a : l ≠ 0 := by linarith
  have b : l - 1 ≠ 0 := by linarith
  have c : 2*l+1 ≠ 0 := by linarith
  field_simp; ring


theorem mode_den_ne (s x : ℝ) {h : ℝ} (hh : h ≠ 0) : (s:ℂ)^2 - ((x:ℂ) + h*I)^2 ≠ 0 := by
  have e : (s:ℂ)^2 - ((x:ℂ) + h*I)^2 = ((s:ℂ) - x - h*I) * ((s:ℂ) + x + h*I) := by ring
  rw [e]
  refine mul_ne_zero ?_ ?_ <;> (intro e; have := congrArg Complex.im e; simp at this; exact hh this)

/-- one oscillator, any frequency s > 0 and any switch-on rate h > 0: the weighted band integral is pi k with 0 < k < 2 -/
theorem mode_value {s h : ℝ} (hs : 0 < s) (hh : 0 < h) :
    ∃ k : ℝ, 0 < k ∧ k < 2 ∧
      ∫ θ in (0:ℝ)..(2*Real.pi), (Real.sin θ : ℂ)^2 / ((s:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2) = ((Real.pi*k : ℝ) : ℂ) := by
  have im : ((s:ℂ) - h*I).im ≠ 0 := by simp; exact hh.ne'
  obtain ⟨q, h0, hq, hZ⟩ := exists_root im
  have hr : ((q + q⁻¹)/2).re = s := by rw [hZ]; simp
  have kv := kernel_value h0 hs.ne' hr
  obtain ⟨k0, k1⟩ := kernel_range (norm_pos_iff.mpr h0) hq
  refine ⟨2*q.re/s, by rw [kv]; exact k0, by rw [kv]; exact k1, ?_⟩
  rw [mode_integral h0 hq hs.ne' hh.ne' hZ]
  congr 1; ring

/-- the same for every real frequency s, zero included (by continuity) -/
theorem mode_le (s : ℝ) {h : ℝ} (hh : 0 < h) :
    (∫ θ in (0:ℝ)..(2*Real.pi), (Real.sin θ : ℂ)^2 / ((s:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2)).re ≤ 2*Real.pi := by
  have key : ∀ t : ℝ, t ≠ 0 →
      (∫ θ in (0:ℝ)..(2*Real.pi), (Real.sin θ : ℂ)^2 / ((t:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2)).re ≤ 2*Real.pi := by
    intro t ht
    obtain ⟨k, _, k2, hk⟩ := mode_value (abs_pos.mpr ht) hh
    have e : ((|t| : ℝ):ℂ)^2 = (t:ℂ)^2 := by rw [← Complex.ofReal_pow, sq_abs, Complex.ofReal_pow]
    rw [e] at hk
    rw [hk, Complex.ofReal_re]; nlinarith [Real.pi_pos]
  rcases eq_or_ne s 0 with rfl | hs
  · have c1 : Continuous fun p : ℝ × ℝ => (Real.sin p.2 : ℂ)^2 :=
      (Complex.continuous_ofReal.comp (Real.continuous_sin.comp continuous_snd)).pow 2
    have c2 : Continuous fun p : ℝ × ℝ => (p.1:ℂ)^2 - ((Real.cos p.2 : ℂ) + h*I)^2 :=
      ((Complex.continuous_ofReal.comp continuous_fst).pow 2).sub
        (((Complex.continuous_ofReal.comp (Real.continuous_cos.comp continuous_snd)).add continuous_const).pow 2)
    have c3 : Continuous (Function.uncurry fun (t θ : ℝ) => (Real.sin θ : ℂ)^2 / ((t:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2)) :=
      c1.div c2 (fun p => mode_den_ne p.1 (Real.cos p.2) hh.ne')
    have cont := Complex.continuous_re.comp
      (intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' (μ := volume) c3 0 (2*Real.pi))
    have lim := (cont.tendsto 0).mono_left (nhdsWithin_le_nhds (s := {(0:ℝ)}ᶜ))
    exact le_of_tendsto lim (eventually_mem_nhdsWithin.mono fun t ht => key t ht)
  · exact key s hs

theorem den_norm (O w : ℝ) {eta : ℝ} (he : 0 < eta) : eta^2 ≤ ‖(O:ℂ)^2 - ((w:ℂ) + eta*I)^2‖ := by
  have e : (O:ℂ)^2 - ((w:ℂ) + eta*I)^2 = ((O:ℂ) - w - eta*I) * ((O:ℂ) + w + eta*I) := by ring
  have a : eta ≤ ‖(O:ℂ) - w - eta*I‖ := by
    have := Complex.abs_im_le_norm ((O:ℂ) - w - eta*I)
    simp at this; rwa [abs_of_pos he] at this
  have b : eta ≤ ‖(O:ℂ) + w + eta*I‖ := by
    have := Complex.abs_im_le_norm ((O:ℂ) + w + eta*I)
    simp at this; rwa [abs_of_pos he] at this
  rw [e, norm_mul, sq]; exact mul_le_mul a b he.le (norm_nonneg _)

/-- the band variable x = cos θ: the weight (2/pi) sqrt(1-x^2) dx on [-1,1] is (1/pi) sin^2 θ dθ on [0, 2 pi] -/
theorem to_angle {g : ℝ → ℝ} (hg : Continuous g) :
    2/Real.pi * ∫ x in (-1:ℝ)..1, √(1-x^2) * g x = 1/Real.pi * ∫ θ in (0:ℝ)..(2*Real.pi), Real.sin θ^2 * g (Real.cos θ) := by
  have F : Continuous fun x : ℝ => √(1-x^2) * g x := by fun_prop
  have sub := intervalIntegral.integral_comp_mul_deriv (a := Real.pi) (b := 0) (f := Real.cos) (f' := fun θ => -Real.sin θ)
    (g := fun x : ℝ => √(1-x^2) * g x) (fun θ _ => Real.hasDerivAt_cos θ) (Real.continuous_sin.neg.continuousOn) F
  rw [Real.cos_pi, Real.cos_zero] at sub
  let H : ℝ → ℝ := fun θ => Real.sin θ^2 * g (Real.cos θ)
  have cH : Continuous H := (Real.continuous_sin.pow 2).mul (hg.comp Real.continuous_cos)
  have half : ∫ x in (-1:ℝ)..1, √(1-x^2) * g x = ∫ θ in (0:ℝ)..Real.pi, H θ := by
    rw [← sub, intervalIntegral.integral_symm, ← intervalIntegral.integral_neg]
    refine intervalIntegral.integral_congr fun θ hθ => ?_
    rw [Set.uIcc_of_le Real.pi_pos.le] at hθ
    have s0 : 0 ≤ Real.sin θ := Real.sin_nonneg_of_mem_Icc hθ
    show -((√(1-Real.cos θ^2) * g (Real.cos θ)) * (-Real.sin θ)) = Real.sin θ^2 * g (Real.cos θ)
    rw [← Real.sin_sq, Real.sqrt_sq s0]; ring
  have back : ∫ θ in Real.pi..(2*Real.pi), H θ = ∫ θ in (0:ℝ)..Real.pi, H θ := by
    have t := intervalIntegral.integral_comp_sub_left (a := 0) (b := Real.pi) H (2*Real.pi)
    rw [show 2*Real.pi - Real.pi = Real.pi by ring, sub_zero] at t
    rw [← t]
    refine intervalIntegral.integral_congr fun θ _ => ?_
    show Real.sin (2*Real.pi - θ)^2 * g (Real.cos (2*Real.pi - θ)) = Real.sin θ^2 * g (Real.cos θ)
    rw [Real.sin_two_pi_sub, Real.cos_two_pi_sub, neg_sq]
  have full : ∫ θ in (0:ℝ)..(2*Real.pi), H θ = 2 * ∫ θ in (0:ℝ)..Real.pi, H θ := by
    rw [← intervalIntegral.integral_add_adjacent_intervals (cH.intervalIntegrable 0 Real.pi)
      (cH.intervalIntegrable Real.pi (2*Real.pi)), back]; ring
  rw [half]
  show _ = 1/Real.pi * ∫ θ in (0:ℝ)..(2*Real.pi), H θ
  rw [full]; ring

/-- the in-phase response is continuous across the band -/
theorem chi_cont (μ : Measure ℝ) [IsFiniteMeasure μ] (W0 : ℝ) {eta : ℝ} (he : 0 < eta) :
    Continuous fun x : ℝ => (∫ O : ℝ, 1 / ((O:ℂ)^2 - (((W0*x : ℝ):ℂ) + eta*I)^2) ∂μ).re := by
  refine Complex.continuous_re.comp (MeasureTheory.continuous_of_dominated (bound := fun _ => 1/eta^2) ?_ ?_ (integrable_const _) ?_)
  · intro x
    exact (Continuous.div continuous_const (by fun_prop) (fun O => mode_den_ne O (W0*x) he.ne')).aestronglyMeasurable
  · intro x
    refine Filter.Eventually.of_forall fun O => ?_
    rw [norm_div, norm_one]
    exact div_le_div₀ zero_le_one le_rfl (by positivity) (den_norm O _ he)
  · refine Filter.Eventually.of_forall fun O => ?_
    exact Continuous.div continuous_const (by fun_prop) (fun x => mode_den_ne O (W0*x) he.ne')

/-- INEQUALITY (2) of the note. A medium whose response is a positive, finite spectrum mu of oscillators, discrete or continuous, driven
at omega + i eta with any switch-on rate eta > 0: the weighted average of its in-phase response over the band is at most
2 (total weight)/W0^2. -/
theorem band_average (μ : Measure ℝ) [IsFiniteMeasure μ] {W0 eta : ℝ} (hW : 0 < W0) (he : 0 < eta) :
    2/Real.pi * ∫ x in (-1:ℝ)..1, √(1-x^2) * (∫ O : ℝ, 1 / ((O:ℂ)^2 - (((W0*x : ℝ):ℂ) + eta*I)^2) ∂μ).re
      ≤ 2 * μ.real Set.univ / W0^2 := by
  have hp := Real.pi_pos
  have hWc : (W0:ℂ) ≠ 0 := by exact_mod_cast hW.ne'
  have h2 : (0:ℝ) ≤ 2*Real.pi := by positivity
  let G : ℝ → ℝ → ℂ := fun θ O => (Real.sin θ : ℂ)^2 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2)
  have cG : Continuous (Function.uncurry G) := by
    have c1 : Continuous fun p : ℝ × ℝ => (Real.sin p.1 : ℂ)^2 :=
      (Complex.continuous_ofReal.comp (Real.continuous_sin.comp continuous_fst)).pow 2
    have c2 : Continuous fun p : ℝ × ℝ => (p.2:ℂ)^2 - (((W0*Real.cos p.1 : ℝ):ℂ) + eta*I)^2 :=
      ((Complex.continuous_ofReal.comp continuous_snd).pow 2).sub
        (((Complex.continuous_ofReal.comp (continuous_const.mul (Real.continuous_cos.comp continuous_fst))).add
          continuous_const).pow 2)
    exact c1.div c2 (fun p => mode_den_ne p.2 (W0*Real.cos p.1) he.ne')
  have bG : ∀ θ O, ‖G θ O‖ ≤ 1/eta^2 := by
    intro θ O
    have n1 : ‖(Real.sin θ : ℂ)^2‖ ≤ 1 := by
      rw [norm_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs]; exact Real.sin_sq_le_one θ
    show ‖(Real.sin θ : ℂ)^2 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2)‖ ≤ 1/eta^2
    rw [norm_div]
    exact div_le_div₀ zero_le_one n1 (by positivity) (den_norm O _ he)
  let ν : Measure ℝ := volume.restrict (Set.Ioc 0 (2*Real.pi))
  have iG : Integrable (Function.uncurry G) (ν.prod μ) :=
    Integrable.of_bound cG.aestronglyMeasurable (1/eta^2) (Filter.Eventually.of_forall fun p => bG p.1 p.2)
  have swap : ∫ θ, ∫ O, G θ O ∂μ ∂ν = ∫ O, ∫ θ, G θ O ∂ν ∂μ := integral_integral_swap iG
  have up : (∫ O, ∫ θ, G θ O ∂ν ∂μ).re ≤ 2*Real.pi/W0^2 * μ.real Set.univ := by
    have ii : Integrable (fun O => ∫ θ, G θ O ∂ν) μ := iG.integral_prod_right
    have e0 : (∫ O, ∫ θ, G θ O ∂ν ∂μ).re = ∫ O, (∫ θ, G θ O ∂ν).re ∂μ := (Complex.reCLM.integral_comp_comm ii).symm
    have pt : ∀ O, (∫ θ, G θ O ∂ν).re ≤ 2*Real.pi/W0^2 := by
      intro O
      have e : ∫ θ, G θ O ∂ν = ((1/W0^2 : ℝ):ℂ) * ∫ θ in (0:ℝ)..(2*Real.pi),
          (Real.sin θ : ℂ)^2 / (((O/W0 : ℝ):ℂ)^2 - ((Real.cos θ : ℂ) + ((eta/W0 : ℝ):ℂ)*I)^2) := by
        rw [← intervalIntegral.integral_const_mul, intervalIntegral.integral_of_le h2]
        refine integral_congr_ae (Filter.Eventually.of_forall fun θ => ?_)
        have q1 : ((O/W0 : ℝ):ℂ)^2 - ((Real.cos θ : ℂ) + ((eta/W0 : ℝ):ℂ)*I)^2
            = ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2)/(W0:ℂ)^2 := by push_cast; field_simp
        have q2 := mode_den_ne O (W0*Real.cos θ) he.ne'
        show (Real.sin θ : ℂ)^2 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2) = _
        beta_reduce
        rw [q1, div_div_eq_mul_div, ← mul_div_assoc]
        congr 1
        push_cast; field_simp
      have m := mode_le (O/W0) (h := eta/W0) (div_pos he hW)
      rw [e, Complex.re_ofReal_mul]
      calc _ ≤ 1/W0^2 * (2*Real.pi) := mul_le_mul_of_nonneg_left m (by positivity)
        _ = _ := by ring
    rw [e0]
    calc ∫ O, (∫ θ, G θ O ∂ν).re ∂μ ≤ ∫ _O, 2*Real.pi/W0^2 ∂μ :=
          integral_mono (Complex.reCLM.integrable_comp ii) (integrable_const _) pt
      _ = 2*Real.pi/W0^2 * μ.real Set.univ := by rw [MeasureTheory.integral_const, smul_eq_mul, mul_comm]
  have ii : Integrable (fun θ => ∫ O, G θ O ∂μ) ν := iG.integral_prod_left
  have e0 : (∫ θ, ∫ O, G θ O ∂μ ∂ν).re = ∫ θ, (∫ O, G θ O ∂μ).re ∂ν := (Complex.reCLM.integral_comp_comm ii).symm
  have e1 : ∫ θ in (0:ℝ)..(2*Real.pi), Real.sin θ^2 * (∫ O : ℝ, 1 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2) ∂μ).re
      = (∫ θ, ∫ O, G θ O ∂μ ∂ν).re := by
    rw [e0, intervalIntegral.integral_of_le h2]
    refine integral_congr_ae (Filter.Eventually.of_forall fun θ => ?_)
    have e : ∫ O, G θ O ∂μ = ((Real.sin θ^2 : ℝ):ℂ) * ∫ O : ℝ, 1 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2) ∂μ := by
      rw [← MeasureTheory.integral_const_mul]
      refine integral_congr_ae (Filter.Eventually.of_forall fun O => ?_)
      show (Real.sin θ : ℂ)^2 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2) = _
      push_cast; ring
    show _ = (∫ O, G θ O ∂μ).re
    rw [e, Complex.re_ofReal_mul]
  rw [to_angle (chi_cont μ W0 he), e1, swap]
  calc 1/Real.pi * _ ≤ 1/Real.pi * (2*Real.pi/W0^2 * μ.real Set.univ) := mul_le_mul_of_nonneg_left up (by positivity)
    _ = _ := by field_simp

/-- MAIN. If the in-phase response of such a medium is at least C at every |omega| <= W0, then C <= 2 (total weight)/W0^2. -/
theorem response_bound (μ : Measure ℝ) [IsFiniteMeasure μ] {W0 eta C : ℝ} (hW : 0 < W0) (he : 0 < eta)
    (keep : ∀ w : ℝ, |w| ≤ W0 → C ≤ (∫ O : ℝ, 1 / ((O:ℂ)^2 - ((w:ℂ) + eta*I)^2) ∂μ).re) :
    C ≤ 2 * μ.real Set.univ / W0^2 := by
  have hp := Real.pi_pos
  have cw : Continuous fun x : ℝ => √(1-x^2) := by fun_prop
  have low : ∫ x in (-1:ℝ)..1, √(1-x^2) * C
      ≤ ∫ x in (-1:ℝ)..1, √(1-x^2) * (∫ O : ℝ, 1 / ((O:ℂ)^2 - (((W0*x : ℝ):ℂ) + eta*I)^2) ∂μ).re := by
    refine intervalIntegral.integral_mono_on (by norm_num) ((cw.mul continuous_const).intervalIntegrable _ _)
      ((cw.mul (chi_cont μ W0 he)).intervalIntegrable _ _) fun x hx => ?_
    refine mul_le_mul_of_nonneg_left (keep _ ?_) (Real.sqrt_nonneg _)
    rw [abs_mul, abs_of_pos hW]; exact mul_le_of_le_one_right hW.le (abs_le.2 hx)
  rw [intervalIntegral.integral_mul_const, integral_sqrt_one_sub_sq] at low
  calc C = 2/Real.pi * (Real.pi/2 * C) := by field_simp
    _ ≤ 2/Real.pi * _ := mul_le_mul_of_nonneg_left low (by positivity)
    _ ≤ _ := band_average μ hW he

/-- if nothing is absorbed below W0 the static response is at most (total weight)/W0^2: the constant is then 1 -/
theorem gap_bound (μ : Measure ℝ) [IsFiniteMeasure μ] {W0 : ℝ} (hW : 0 < W0) (gap : ∀ᵐ O ∂μ, W0 ≤ |O|) :
    ∫ O : ℝ, 1/O^2 ∂μ ≤ μ.real Set.univ / W0^2 := by
  have pt : ∀ᵐ O ∂μ, 1/O^2 ≤ 1/W0^2 := gap.mono fun O h => by
    rw [← sq_abs O]; exact one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ hW.le h 2)
  have ii : Integrable (fun O : ℝ => 1/O^2) μ :=
    Integrable.of_bound (measurable_const.div (measurable_id.pow_const 2)).aestronglyMeasurable (1/W0^2)
      (pt.mono fun O h => by rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]; exact h)
  calc ∫ O : ℝ, 1/O^2 ∂μ ≤ ∫ _O, 1/W0^2 ∂μ := integral_mono_ae ii (integrable_const _) pt
    _ = μ.real Set.univ / W0^2 := by rw [MeasureTheory.integral_const, smul_eq_mul, mul_one_div]

/-- response of the extremal spectrum, whose weight on the frequency cos phi is cos^2 phi dphi -/
theorem chi_ext {q : ℂ} (h0 : q ≠ 0) (hq : ‖q‖ < 1) :
    ∫ φ in (0:ℝ)..(2*Real.pi), (Real.cos φ : ℂ)^2 / ((Real.cos φ : ℂ)^2 - ((q + q⁻¹)/2)^2) = 2*Real.pi*(1 - (1+q^2)/(1-q^2)) := by
  have hn : ‖-q‖ < 1 := by rwa [norm_neg]
  have hs : 1 - q^2 ≠ 0 := sq_ne hq
  have pt : ∀ φ : ℝ, (Real.cos φ : ℂ)^2 / ((Real.cos φ : ℂ)^2 - ((q + q⁻¹)/2)^2)
      = 1 - ((1+q^2)/2 * (1 - 2*q*(Real.cos φ : ℂ) + q^2)⁻¹ + (1+q^2)/2 * (1 - 2*(-q)*(Real.cos φ : ℂ) + (-q)^2)⁻¹) := by
    intro φ
    have a := den_ne hq φ; have b := den_ne hn φ
    generalize (Real.cos φ : ℂ) = c at a b ⊢
    have e : c^2 - ((q + q⁻¹)/2)^2 = -((1 - 2*q*c + q^2) * (1 - 2*(-q)*c + (-q)^2))/(4*q^2) := by field_simp; ring
    have ne : -((1 - 2*q*c + q^2) * (1 - 2*(-q)*c + (-q)^2))/(4*q^2) ≠ 0 :=
      div_ne_zero (neg_ne_zero.mpr (mul_ne_zero a b)) (mul_ne_zero (by norm_num) (pow_ne_zero 2 h0))
    rw [e, div_eq_iff ne]
    have ia := mul_inv_cancel₀ a; have ib := mul_inv_cancel₀ b
    generalize (1 - 2*q*c + q^2)⁻¹ = A at ia ⊢
    generalize (1 - 2*(-q)*c + (-q)^2)⁻¹ = B at ib ⊢
    field_simp
    linear_combination (-(1+q^2)/1 * (1 - 2*(-q)*c + (-q)^2)) * ia + (-(1+q^2)/1 * (1 - 2*q*c + q^2)) * ib
  have i1 : IntervalIntegrable (fun φ : ℝ => (1+q^2)/2 * (1 - 2*q*(Real.cos φ : ℂ) + q^2)⁻¹) volume 0 (2*Real.pi) :=
    (continuous_const.mul (den_cont hq)).intervalIntegrable _ _
  have i2 : IntervalIntegrable (fun φ : ℝ => (1+q^2)/2 * (1 - 2*(-q)*(Real.cos φ : ℂ) + (-q)^2)⁻¹) volume 0 (2*Real.pi) :=
    (continuous_const.mul (den_cont hn)).intervalIntegrable _ _
  have i0 : IntervalIntegrable (fun _ : ℝ => (1:ℂ)) volume 0 (2*Real.pi) := continuous_const.intervalIntegrable _ _
  rw [intervalIntegral.integral_congr (fun φ _ => pt φ), intervalIntegral.integral_sub i0 (i1.add i2), intervalIntegral.integral_add i1 i2,
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, poisson hq, poisson hn, intervalIntegral.integral_const, neg_sq]
  simp only [sub_zero, Complex.real_smul]
  push_cast; field_simp; ring

/-- the extremal spectrum: weight cos^2 phi dphi carried to the frequency cos phi -/
noncomputable def ext : Measure ℝ :=
  Measure.map Real.cos ((volume.restrict (Set.Ioc 0 (2*Real.pi))).withDensity fun φ => ((Real.toNNReal (Real.cos φ^2) : NNReal) : ENNReal))

theorem ext_integral {g : ℝ → ℂ} (hg : Measurable g) :
    ∫ O, g O ∂ext = ∫ φ in (0:ℝ)..(2*Real.pi), (Real.cos φ : ℂ)^2 * g (Real.cos φ) := by
  have m1 : Measurable fun φ : ℝ => Real.toNNReal (Real.cos φ^2) := (Real.measurable_cos.pow_const 2).real_toNNReal
  rw [ext, integral_map Real.measurable_cos.aemeasurable hg.aestronglyMeasurable, integral_withDensity_eq_integral_smul m1,
    intervalIntegral.integral_of_le (by positivity)]
  refine integral_congr_ae (Filter.Eventually.of_forall fun φ => ?_)
  show Real.toNNReal (Real.cos φ^2) • g (Real.cos φ) = (Real.cos φ : ℂ)^2 * g (Real.cos φ)
  rw [NNReal.smul_def, Real.coe_toNNReal _ (sq_nonneg _), Complex.real_smul]; push_cast; ring

theorem ext_mass : IsFiniteMeasure ext ∧ ext.real Set.univ = Real.pi := by
  have fin : IsFiniteMeasure ext := by
    have : IsFiniteMeasure ((volume.restrict (Set.Ioc 0 (2*Real.pi))).withDensity fun φ => ((Real.toNNReal (Real.cos φ^2) : NNReal) : ENNReal)) := by
      apply isFiniteMeasure_withDensity
      refine ne_of_lt (lt_of_le_of_lt (lintegral_mono (g := fun _ => 1) fun φ => ?_) ?_)
      · show ((Real.toNNReal (Real.cos φ^2) : NNReal) : ENNReal) ≤ 1
        exact_mod_cast Real.toNNReal_le_one.mpr (Real.cos_sq_le_one φ)
      · simp; exact ENNReal.mul_lt_top (by simp) ENNReal.ofReal_lt_top
    unfold ext; infer_instance
  refine ⟨fin, ?_⟩
  have h := ext_integral (g := fun _ => 1) measurable_const
  rw [MeasureTheory.integral_const] at h
  have c : ∫ φ in (0:ℝ)..(2*Real.pi), (Real.cos φ : ℂ)^2 * 1 = ((∫ φ in (0:ℝ)..(2*Real.pi), Real.cos φ^2 : ℝ) : ℂ) := by
    rw [← intervalIntegral.integral_ofReal]; congr 1; ext φ; push_cast; ring
  rw [c, integral_cos_sq] at h
  have h' := congrArg Complex.re h
  simp at h'
  linarith

theorem re_small {p : ℂ} {δ : ℝ} (hδ : 0 < δ) (h1 : (p^2).re ≤ δ^2/2) (h2 : (p^2).im^2 ≤ 2*δ^4) : p.re ≤ δ := by
  by_contra h
  rw [not_le] at h
  have r1 : (p^2).re = p.re^2 - p.im^2 := by simp [sq]
  have r2 : (p^2).im = 2*p.re*p.im := by simp [sq]; ring
  rw [r1] at h1; rw [r2] at h2
  have u2 : δ^2 < p.re^2 := by nlinarith
  have v2 : δ^2/2 < p.im^2 := by linarith
  have : δ^2 * (δ^2/2) < p.re^2 * p.im^2 := mul_lt_mul'' u2 v2 (by positivity) (by positivity)
  nlinarith

theorem edge {x η a : ℝ} (ha : 0 < a) (hx : x^2 ≤ 1 - a) (hη : 0 < η) (hη1 : η ≤ 1) :
    (((x:ℂ) + η*I)^2/(((x:ℂ) + η*I)^2 - 1)).re ≤ 4*η^2/a^2 ∧ (((x:ℂ) + η*I)^2/(((x:ℂ) + η*I)^2 - 1)).im^2 ≤ 4*η^2/a^4 := by
  have z2 : ((x:ℂ) + η*I)^2 = ⟨x^2 - η^2, 2*x*η⟩ := by
    apply Complex.ext
    · simp [sq]
    · simp [sq]; ring
  have w2 : ((x:ℂ) + η*I)^2 - 1 = ⟨x^2 - η^2 - 1, 2*x*η⟩ := by rw [z2]; apply Complex.ext <;> simp
  have x1 : x^2 ≤ 1 := by linarith
  have e2 : η^2 ≤ 1 := by nlinarith
  have hD : a^2 ≤ (x^2 - η^2 - 1)*(x^2 - η^2 - 1) + 2*x*η*(2*x*η) := by
    have : a ≤ 1 + η^2 - x^2 := by nlinarith [sq_nonneg η]
    nlinarith [sq_nonneg (x*η), mul_self_le_mul_self ha.le this]
  have hD4 : a^4 ≤ ((x^2 - η^2 - 1)*(x^2 - η^2 - 1) + 2*x*η*(2*x*η))^2 := by
    calc a^4 = (a^2)^2 := by ring
      _ ≤ _ := pow_le_pow_left₀ (sq_nonneg a) hD 2
  have n1 : (x^2 - η^2)*(x^2 - η^2 - 1) + 2*x*η*(2*x*η) ≤ 4*η^2 := by
    nlinarith [mul_nonneg (sq_nonneg x) (sub_nonneg.mpr x1), mul_nonneg (sq_nonneg η) (sub_nonneg.mpr x1), mul_nonneg (sq_nonneg η) (sub_nonneg.mpr e2)]
  have n2 : (2*x*η*(x^2 - η^2 - 1) - (x^2 - η^2)*(2*x*η))^2 ≤ 4*η^2 := by
    nlinarith [mul_nonneg (sq_nonneg η) (sub_nonneg.mpr x1)]
  rw [w2, z2, Complex.div_re, Complex.div_im, Complex.normSq_mk]
  constructor
  · rw [← add_div]; exact div_le_div₀ (by positivity) n1 (by positivity) hD
  · rw [← sub_div, div_pow]; exact div_le_div₀ (by positivity) n2 (by positivity) hD4

/-- 2 is the best constant: for every c < 2 a passive medium keeps its in-phase response above c (total weight)/W0^2 on the whole band -/
theorem sharp {c : ℝ} (hc : c < 2) : ∃ μ : Measure ℝ, IsFiniteMeasure μ ∧ ∃ W0 eta C : ℝ, 0 < W0 ∧ 0 < eta ∧
    (∀ w : ℝ, |w| ≤ W0 → C ≤ (∫ O : ℝ, 1 / ((O:ℂ)^2 - ((w:ℂ) + eta*I)^2) ∂μ).re) ∧ c * μ.real Set.univ / W0^2 < C := by
  obtain ⟨fin, mass⟩ := ext_mass
  obtain ⟨a, ha, ha2, hac⟩ : ∃ a : ℝ, 0 < a ∧ a ≤ 1/2 ∧ a ≤ (2-c)/8 :=
    ⟨min (1/2) ((2-c)/8), lt_min (by norm_num) (by linarith), min_le_left _ _, min_le_right _ _⟩
  have hp := Real.pi_pos
  have h1a : 0 < 1 - a := by linarith
  have hs : (Real.sqrt (1-a))^2 = 1 - a := Real.sq_sqrt h1a.le
  have a4 : 0 < a^4/4 := by positivity
  have a41 : a^4/4 ≤ 1 := by have : a^4 ≤ 1 := pow_le_one₀ ha.le (by linarith); linarith
  refine ⟨ext, fin, Real.sqrt (1-a), a^4/4, 2*Real.pi*(1-a), Real.sqrt_pos.mpr h1a, a4, ?_, ?_⟩
  · intro w hw
    have hw2 : w^2 ≤ 1 - a := by rw [← hs, ← sq_abs w]; exact pow_le_pow_left₀ (abs_nonneg w) hw 2
    have im : ((w:ℂ) + ((a^4/4 : ℝ):ℂ)*I).im ≠ 0 := by
      rw [Complex.add_im, Complex.ofReal_im, zero_add, Complex.im_ofReal_mul, Complex.I_im, mul_one]; exact a4.ne'
    obtain ⟨q, h0, hq, hZ⟩ := exists_root im
    have hq2 : 1 - q^2 ≠ 0 := sq_ne hq
    have val : ∫ O : ℝ, 1 / ((O:ℂ)^2 - ((w:ℂ) + ((a^4/4 : ℝ):ℂ)*I)^2) ∂ext = 2*Real.pi*(1 - (1+q^2)/(1-q^2)) := by
      rw [ext_integral (g := fun O : ℝ => 1 / ((O:ℂ)^2 - ((w:ℂ) + ((a^4/4 : ℝ):ℂ)*I)^2)) (by fun_prop), ← chi_ext h0 hq, hZ]
      exact intervalIntegral.integral_congr fun φ _ => by simp only [mul_one_div]
    have psq : ((1+q^2)/(1-q^2))^2 = ((w:ℂ) + ((a^4/4 : ℝ):ℂ)*I)^2/(((w:ℂ) + ((a^4/4 : ℝ):ℂ)*I)^2 - 1) := by
      rw [← hZ]
      have e : ((q + q⁻¹)/2)^2 - 1 = (1-q^2)^2/(4*q^2) := by field_simp; ring
      rw [e]; field_simp; ring
    obtain ⟨e1, e2⟩ := edge ha hw2 a4 a41
    have pr : ((1+q^2)/(1-q^2)).re ≤ a := by
      apply re_small ha
      · rw [psq]; refine e1.trans ?_
        rw [div_le_iff₀ (by positivity)]
        have : a^4 ≤ 1 := pow_le_one₀ ha.le (by linarith)
        nlinarith [pow_pos ha 4, pow_pos ha 2]
      · rw [psq]; refine e2.trans ?_
        rw [div_le_iff₀ (by positivity)]; nlinarith [pow_pos ha 8]
    rw [val]
    have : (2*(Real.pi:ℂ)*(1 - (1+q^2)/(1-q^2))).re = 2*Real.pi*(1 - ((1+q^2)/(1-q^2)).re) := by
      rw [show (2*(Real.pi:ℂ)) = ((2*Real.pi : ℝ):ℂ) by push_cast; ring, Complex.re_ofReal_mul, Complex.sub_re, Complex.one_re]
    rw [this]
    exact mul_le_mul_of_nonneg_left (by linarith) (by positivity)
  · rw [mass, hs, div_lt_iff₀ h1a]
    have : c < 2*(1-a)*(1-a) := by nlinarith [sq_nonneg a]
    nlinarith

/-! ## Altered statements: every one below must give an error -/

theorem poisson_alt {q : ℂ} (hq : ‖q‖ < 1) :
    ∫ θ in (0:ℝ)..(2*Real.pi), (1 - 2*q*(Real.cos θ : ℂ) + q^2)⁻¹ = 2*Real.pi/(1+q^2) := by
  have hf : DiffContOnCl ℂ (fun z => (1 - q*z)⁻¹) (ball (0:ℂ) 1) := by
    apply DifferentiableOn.diffContOnCl
    rw [closure_ball _ one_ne_zero]
    intro z hz
    have hz1 : ‖z‖ ≤ 1 := by simpa using hz
    have d : DifferentiableAt ℂ (fun z => 1 - q*z) z := by fun_prop
    exact (d.fun_inv (one_sub_ne hq hz1)).differentiableWithinAt
  have hw : q ∈ ball (0:ℂ) 1 := by simpa using hq
  have h := hf.circleIntegral_sub_inv_smul hw
  have hint : ∀ θ : ℝ, deriv (circleMap 0 1) θ • ((circleMap 0 1 θ - q)⁻¹ • (1 - q*circleMap 0 1 θ)⁻¹)
      = I * (1 - 2*q*(Real.cos θ:ℂ) + q^2)⁻¹ := by
    intro θ
    have h1 : cexp (θ*I) * cexp (-(θ*I)) = 1 := by rw [← Complex.exp_add]; simp
    have e0 : cexp (θ*I) ≠ 0 := Complex.exp_ne_zero _
    have hd := den_ne hq θ
    rw [den_eq] at hd ⊢
    have a := left_ne_zero_of_mul hd
    have b := right_ne_zero_of_mul hd
    have c : cexp (θ*I) - q = cexp (θ*I) * (1 - q*cexp (-(θ*I))) := by linear_combination q*h1
    rw [deriv_circleMap]
    simp only [circleMap, zero_add, Complex.ofReal_one, one_mul, smul_eq_mul]
    rw [c]; field_simp
  rw [circleIntegral] at h
  rw [intervalIntegral.integral_congr (g := fun θ : ℝ => I * (1 - 2*q*(Real.cos θ:ℂ) + q^2)⁻¹) (fun θ _ => hint θ),
    intervalIntegral.integral_const_mul, smul_eq_mul] at h
  have hI : I ≠ 0 := I_ne_zero
  apply mul_left_cancel₀ hI
  rw [h, pow_two]; ring

theorem semicircle_alt {q : ℂ} (h0 : q ≠ 0) (hq : ‖q‖ < 1) :
    ∫ θ in (0:ℝ)..(2*Real.pi), (Real.sin θ : ℂ)^2 / ((q + q⁻¹)/2 - (Real.cos θ : ℂ)) = Real.pi*q := by
  have hq2 := sq_ne hq
  have c1 : Continuous fun θ : ℝ => (Real.cos θ : ℂ) := Complex.continuous_ofReal.comp Real.continuous_cos
  have i1 : IntervalIntegrable (fun θ : ℝ => (Real.cos θ : ℂ)) volume 0 (2*Real.pi) := c1.intervalIntegrable _ _
  have i2 : IntervalIntegrable (fun _ : ℝ => (q + q⁻¹)/2) volume 0 (2*Real.pi) := continuous_const.intervalIntegrable _ _
  have i3 : IntervalIntegrable (fun θ : ℝ => (1-q^2)^2/(2*q) * (1 - 2*q*(Real.cos θ:ℂ) + q^2)⁻¹) volume 0 (2*Real.pi) :=
    (continuous_const.mul (den_cont hq)).intervalIntegrable _ _
  rw [intervalIntegral.integral_congr (g := fun θ : ℝ => ((Real.cos θ : ℂ) + (q + q⁻¹)/2) - (1-q^2)^2/(2*q) * (1 - 2*q*(Real.cos θ:ℂ) + q^2)⁻¹)
      (fun θ _ => split h0 hq θ),
    intervalIntegral.integral_sub (i1.add i2) i3, intervalIntegral.integral_add i1 i2,
    intervalIntegral.integral_const_mul, poisson hq, cos_int, intervalIntegral.integral_const]
  simp only [sub_zero, zero_add, Complex.real_smul]
  push_cast; field_simp; ring

theorem mode_integral_alt {q : ℂ} (h0 : q ≠ 0) (hq : ‖q‖ < 1) {s h : ℝ} (hs : s ≠ 0) (hh : h ≠ 0)
    (hZ : (q + q⁻¹)/2 = (s:ℂ) - h*I) :
    ∫ θ in (0:ℝ)..(2*Real.pi), (Real.sin θ : ℂ)^2 / ((s:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2) = ((Real.pi*(q.re/s) : ℝ) : ℂ) := by
  have hs' : (s:ℂ) ≠ 0 := by exact_mod_cast hs
  have k0 : -conj q ≠ 0 := neg_ne_zero.mpr ((map_ne_zero _).mpr h0)
  have k1 : ‖-conj q‖ < 1 := by rw [norm_neg, Complex.norm_conj]; exact hq
  have hZ' : (-conj q + (-conj q)⁻¹)/2 = -((s:ℂ) + h*I) := by
    have := congrArg conj hZ
    simp only [map_div₀, map_add, map_inv₀, map_sub, map_mul, Complex.conj_ofReal, Complex.conj_I, map_ofNat] at this
    rw [inv_neg]; linear_combination -this
  have im1 : ∀ θ : ℝ, (s:ℂ) - h*I - (Real.cos θ : ℂ) ≠ 0 := by
    intro θ e; have := congrArg Complex.im e; simp at this; exact hh this
  have im2 : ∀ θ : ℝ, -((s:ℂ) + h*I) - (Real.cos θ : ℂ) ≠ 0 := by
    intro θ e; have := congrArg Complex.im e; simp at this; exact hh this
  have pf : ∀ θ : ℝ, (Real.sin θ : ℂ)^2 / ((s:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2)
      = 1/(2*s) * ((Real.sin θ : ℂ)^2 / ((q + q⁻¹)/2 - (Real.cos θ : ℂ))) - 1/(2*s) * ((Real.sin θ : ℂ)^2 / ((-conj q + (-conj q)⁻¹)/2 - (Real.cos θ : ℂ))) := by
    intro θ
    rw [hZ, hZ']
    have a := im1 θ; have b := im2 θ
    have e : (s:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2 = -(((s:ℂ) - h*I - (Real.cos θ : ℂ)) * (-((s:ℂ) + h*I) - (Real.cos θ : ℂ))) := by ring
    rw [e]
    generalize hA : (s:ℂ) - h*I - (Real.cos θ : ℂ) = A at a ⊢
    generalize hB : -((s:ℂ) + h*I) - (Real.cos θ : ℂ) = B at b ⊢
    have hAB : A - B = 2*s := by rw [← hA, ← hB]; ring
    have : (Real.sin θ : ℂ)^2 / -(A*B) = 1/(2*s) * ((Real.sin θ : ℂ)^2 * (B - A)/(A*B)) := by
      rw [show B - A = -(2*(s:ℂ)) by linear_combination -hAB]; field_simp
    rw [this]; field_simp
  have cs : Continuous fun θ : ℝ => (Real.sin θ : ℂ)^2 := (Complex.continuous_ofReal.comp Real.continuous_sin).pow 2
  have cc : Continuous fun θ : ℝ => (Real.cos θ : ℂ) := Complex.continuous_ofReal.comp Real.continuous_cos
  have j1 : IntervalIntegrable (fun θ : ℝ => 1/(2*(s:ℂ)) * ((Real.sin θ : ℂ)^2 / ((q + q⁻¹)/2 - (Real.cos θ : ℂ)))) volume 0 (2*Real.pi) :=
    (continuous_const.mul (cs.div (continuous_const.sub cc) (by rw [hZ]; exact im1))).intervalIntegrable _ _
  have j2 : IntervalIntegrable (fun θ : ℝ => 1/(2*(s:ℂ)) * ((Real.sin θ : ℂ)^2 / ((-conj q + (-conj q)⁻¹)/2 - (Real.cos θ : ℂ)))) volume 0 (2*Real.pi) :=
    (continuous_const.mul (cs.div (continuous_const.sub cc) (by rw [hZ']; exact im2))).intervalIntegrable _ _
  rw [intervalIntegral.integral_congr (fun θ _ => pf θ), intervalIntegral.integral_sub j1 j2, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul, semicircle h0 hq, semicircle k0 k1]
  have hre : q + conj q = ((2*q.re : ℝ) : ℂ) := Complex.add_conj q
  have : 1/(2*(s:ℂ)) * (2*Real.pi*q) - 1/(2*s) * (2*Real.pi*(-conj q)) = Real.pi/s * (q + conj q) := by field_simp; ring
  rw [this, hre]; push_cast; field_simp

theorem exists_root_alt {Z : ℂ} (hZ : Z.im ≠ 0) : ∃ q : ℂ, q ≠ 0 ∧ ‖q‖ < 1/2 ∧ (q + q⁻¹)/2 = Z := by
  obtain ⟨w, hw⟩ := IsAlgClosed.exists_eq_mul_self (Z^2 - 1)
  have hp : (Z + w)*(Z - w) = 1 := by linear_combination hw
  have a0 : Z + w ≠ 0 := left_ne_zero_of_mul_eq_one hp
  have b0 : Z - w ≠ 0 := right_ne_zero_of_mul_eq_one hp
  have i1 : (Z+w)⁻¹ = Z - w := inv_eq_of_mul_eq_one_right hp
  have i2 : (Z-w)⁻¹ = Z + w := inv_eq_of_mul_eq_one_left hp
  have hn : ‖Z+w‖ * ‖Z-w‖ = 1 := by rw [← norm_mul, hp, norm_one]
  rcases lt_trichotomy ‖Z+w‖ 1 with h | h | h
  · exact ⟨Z+w, a0, h, by rw [i1]; ring⟩
  · exfalso
    have e : Z - w = conj (Z+w) := by rw [← i1]; exact Complex.inv_eq_conj h
    have r := congrArg Complex.im e
    simp at r
    exact hZ (by linarith)
  · exact ⟨Z-w, b0, by nlinarith [norm_nonneg (Z-w)], by rw [i2]; ring⟩

theorem kernel_value_alt {q : ℂ} {s : ℝ} (h0 : q ≠ 0) (hs : s ≠ 0) (h : ((q + q⁻¹)/2).re = s) :
    2*q.re/s = 3*‖q‖^2/(1+‖q‖^2) := by
  have hn : ‖q‖^2 ≠ 0 := pow_ne_zero 2 (norm_ne_zero_iff.mpr h0)
  have h1 : (1:ℝ) + ‖q‖^2 ≠ 0 := by positivity
  rw [re_half h0] at h
  have hr : q.re ≠ 0 := by rintro hr; rw [hr] at h; simp at h; exact hs h.symm
  rw [← h]; field_simp; ring

theorem kernel_range_alt {b : ℝ} (h0 : 0 < b) (h1 : b < 1) : 0 < 4*b^2/(1+b^2) ∧ 4*b^2/(1+b^2) < 1 := by
  refine ⟨by positivity, ?_⟩
  rw [div_lt_iff₀ (by positivity)]; nlinarith

theorem mode_value_alt {s h : ℝ} (hs : 0 < s) (hh : 0 < h) :
    ∃ k : ℝ, 0 < k ∧ k < 1 ∧
      ∫ θ in (0:ℝ)..(2*Real.pi), (Real.sin θ : ℂ)^2 / ((s:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2) = ((Real.pi*k : ℝ) : ℂ) := by
  have im : ((s:ℂ) - h*I).im ≠ 0 := by simp; exact hh.ne'
  obtain ⟨q, h0, hq, hZ⟩ := exists_root im
  have hr : ((q + q⁻¹)/2).re = s := by rw [hZ]; simp
  have kv := kernel_value h0 hs.ne' hr
  obtain ⟨k0, k1⟩ := kernel_range (norm_pos_iff.mpr h0) hq
  refine ⟨2*q.re/s, by rw [kv]; exact k0, by rw [kv]; exact k1, ?_⟩
  rw [mode_integral h0 hq hs.ne' hh.ne' hZ]
  congr 1; ring

theorem mode_le_alt (s : ℝ) {h : ℝ} (hh : 0 < h) :
    (∫ θ in (0:ℝ)..(2*Real.pi), (Real.sin θ : ℂ)^2 / ((s:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2)).re ≤ Real.pi := by
  have key : ∀ t : ℝ, t ≠ 0 →
      (∫ θ in (0:ℝ)..(2*Real.pi), (Real.sin θ : ℂ)^2 / ((t:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2)).re ≤ 2*Real.pi := by
    intro t ht
    obtain ⟨k, _, k2, hk⟩ := mode_value (abs_pos.mpr ht) hh
    have e : ((|t| : ℝ):ℂ)^2 = (t:ℂ)^2 := by rw [← Complex.ofReal_pow, sq_abs, Complex.ofReal_pow]
    rw [e] at hk
    rw [hk, Complex.ofReal_re]; nlinarith [Real.pi_pos]
  rcases eq_or_ne s 0 with rfl | hs
  · have c1 : Continuous fun p : ℝ × ℝ => (Real.sin p.2 : ℂ)^2 :=
      (Complex.continuous_ofReal.comp (Real.continuous_sin.comp continuous_snd)).pow 2
    have c2 : Continuous fun p : ℝ × ℝ => (p.1:ℂ)^2 - ((Real.cos p.2 : ℂ) + h*I)^2 :=
      ((Complex.continuous_ofReal.comp continuous_fst).pow 2).sub
        (((Complex.continuous_ofReal.comp (Real.continuous_cos.comp continuous_snd)).add continuous_const).pow 2)
    have c3 : Continuous (Function.uncurry fun (t θ : ℝ) => (Real.sin θ : ℂ)^2 / ((t:ℂ)^2 - ((Real.cos θ : ℂ) + h*I)^2)) :=
      c1.div c2 (fun p => mode_den_ne p.1 (Real.cos p.2) hh.ne')
    have cont := Complex.continuous_re.comp
      (intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' (μ := volume) c3 0 (2*Real.pi))
    have lim := (cont.tendsto 0).mono_left (nhdsWithin_le_nhds (s := {(0:ℝ)}ᶜ))
    exact le_of_tendsto lim (eventually_mem_nhdsWithin.mono fun t ht => key t ht)
  · exact key s hs

theorem to_angle_alt {g : ℝ → ℝ} (hg : Continuous g) :
    2/Real.pi * ∫ x in (-1:ℝ)..1, √(1-x^2) * g x = 2/Real.pi * ∫ θ in (0:ℝ)..(2*Real.pi), Real.sin θ^2 * g (Real.cos θ) := by
  have F : Continuous fun x : ℝ => √(1-x^2) * g x := by fun_prop
  have sub := intervalIntegral.integral_comp_mul_deriv (a := Real.pi) (b := 0) (f := Real.cos) (f' := fun θ => -Real.sin θ)
    (g := fun x : ℝ => √(1-x^2) * g x) (fun θ _ => Real.hasDerivAt_cos θ) (Real.continuous_sin.neg.continuousOn) F
  rw [Real.cos_pi, Real.cos_zero] at sub
  let H : ℝ → ℝ := fun θ => Real.sin θ^2 * g (Real.cos θ)
  have cH : Continuous H := (Real.continuous_sin.pow 2).mul (hg.comp Real.continuous_cos)
  have half : ∫ x in (-1:ℝ)..1, √(1-x^2) * g x = ∫ θ in (0:ℝ)..Real.pi, H θ := by
    rw [← sub, intervalIntegral.integral_symm, ← intervalIntegral.integral_neg]
    refine intervalIntegral.integral_congr fun θ hθ => ?_
    rw [Set.uIcc_of_le Real.pi_pos.le] at hθ
    have s0 : 0 ≤ Real.sin θ := Real.sin_nonneg_of_mem_Icc hθ
    show -((√(1-Real.cos θ^2) * g (Real.cos θ)) * (-Real.sin θ)) = Real.sin θ^2 * g (Real.cos θ)
    rw [← Real.sin_sq, Real.sqrt_sq s0]; ring
  have back : ∫ θ in Real.pi..(2*Real.pi), H θ = ∫ θ in (0:ℝ)..Real.pi, H θ := by
    have t := intervalIntegral.integral_comp_sub_left (a := 0) (b := Real.pi) H (2*Real.pi)
    rw [show 2*Real.pi - Real.pi = Real.pi by ring, sub_zero] at t
    rw [← t]
    refine intervalIntegral.integral_congr fun θ _ => ?_
    show Real.sin (2*Real.pi - θ)^2 * g (Real.cos (2*Real.pi - θ)) = Real.sin θ^2 * g (Real.cos θ)
    rw [Real.sin_two_pi_sub, Real.cos_two_pi_sub, neg_sq]
  have full : ∫ θ in (0:ℝ)..(2*Real.pi), H θ = 2 * ∫ θ in (0:ℝ)..Real.pi, H θ := by
    rw [← intervalIntegral.integral_add_adjacent_intervals (cH.intervalIntegrable 0 Real.pi)
      (cH.intervalIntegrable Real.pi (2*Real.pi)), back]; ring
  rw [half]
  show _ = 1/Real.pi * ∫ θ in (0:ℝ)..(2*Real.pi), H θ
  rw [full]; ring

theorem band_average_alt (μ : Measure ℝ) [IsFiniteMeasure μ] {W0 eta : ℝ} (hW : 0 < W0) (he : 0 < eta) :
    2/Real.pi * ∫ x in (-1:ℝ)..1, √(1-x^2) * (∫ O : ℝ, 1 / ((O:ℂ)^2 - (((W0*x : ℝ):ℂ) + eta*I)^2) ∂μ).re
      ≤ 1 * μ.real Set.univ / W0^2 := by
  have hp := Real.pi_pos
  have hWc : (W0:ℂ) ≠ 0 := by exact_mod_cast hW.ne'
  have h2 : (0:ℝ) ≤ 2*Real.pi := by positivity
  let G : ℝ → ℝ → ℂ := fun θ O => (Real.sin θ : ℂ)^2 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2)
  have cG : Continuous (Function.uncurry G) := by
    have c1 : Continuous fun p : ℝ × ℝ => (Real.sin p.1 : ℂ)^2 :=
      (Complex.continuous_ofReal.comp (Real.continuous_sin.comp continuous_fst)).pow 2
    have c2 : Continuous fun p : ℝ × ℝ => (p.2:ℂ)^2 - (((W0*Real.cos p.1 : ℝ):ℂ) + eta*I)^2 :=
      ((Complex.continuous_ofReal.comp continuous_snd).pow 2).sub
        (((Complex.continuous_ofReal.comp (continuous_const.mul (Real.continuous_cos.comp continuous_fst))).add
          continuous_const).pow 2)
    exact c1.div c2 (fun p => mode_den_ne p.2 (W0*Real.cos p.1) he.ne')
  have bG : ∀ θ O, ‖G θ O‖ ≤ 1/eta^2 := by
    intro θ O
    have n1 : ‖(Real.sin θ : ℂ)^2‖ ≤ 1 := by
      rw [norm_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs]; exact Real.sin_sq_le_one θ
    show ‖(Real.sin θ : ℂ)^2 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2)‖ ≤ 1/eta^2
    rw [norm_div]
    exact div_le_div₀ zero_le_one n1 (by positivity) (den_norm O _ he)
  let ν : Measure ℝ := volume.restrict (Set.Ioc 0 (2*Real.pi))
  have iG : Integrable (Function.uncurry G) (ν.prod μ) :=
    Integrable.of_bound cG.aestronglyMeasurable (1/eta^2) (Filter.Eventually.of_forall fun p => bG p.1 p.2)
  have swap : ∫ θ, ∫ O, G θ O ∂μ ∂ν = ∫ O, ∫ θ, G θ O ∂ν ∂μ := integral_integral_swap iG
  have up : (∫ O, ∫ θ, G θ O ∂ν ∂μ).re ≤ 2*Real.pi/W0^2 * μ.real Set.univ := by
    have ii : Integrable (fun O => ∫ θ, G θ O ∂ν) μ := iG.integral_prod_right
    have e0 : (∫ O, ∫ θ, G θ O ∂ν ∂μ).re = ∫ O, (∫ θ, G θ O ∂ν).re ∂μ := (Complex.reCLM.integral_comp_comm ii).symm
    have pt : ∀ O, (∫ θ, G θ O ∂ν).re ≤ 2*Real.pi/W0^2 := by
      intro O
      have e : ∫ θ, G θ O ∂ν = ((1/W0^2 : ℝ):ℂ) * ∫ θ in (0:ℝ)..(2*Real.pi),
          (Real.sin θ : ℂ)^2 / (((O/W0 : ℝ):ℂ)^2 - ((Real.cos θ : ℂ) + ((eta/W0 : ℝ):ℂ)*I)^2) := by
        rw [← intervalIntegral.integral_const_mul, intervalIntegral.integral_of_le h2]
        refine integral_congr_ae (Filter.Eventually.of_forall fun θ => ?_)
        have q1 : ((O/W0 : ℝ):ℂ)^2 - ((Real.cos θ : ℂ) + ((eta/W0 : ℝ):ℂ)*I)^2
            = ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2)/(W0:ℂ)^2 := by push_cast; field_simp
        have q2 := mode_den_ne O (W0*Real.cos θ) he.ne'
        show (Real.sin θ : ℂ)^2 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2) = _
        beta_reduce
        rw [q1, div_div_eq_mul_div, ← mul_div_assoc]
        congr 1
        push_cast; field_simp
      have m := mode_le (O/W0) (h := eta/W0) (div_pos he hW)
      rw [e, Complex.re_ofReal_mul]
      calc _ ≤ 1/W0^2 * (2*Real.pi) := mul_le_mul_of_nonneg_left m (by positivity)
        _ = _ := by ring
    rw [e0]
    calc ∫ O, (∫ θ, G θ O ∂ν).re ∂μ ≤ ∫ _O, 2*Real.pi/W0^2 ∂μ :=
          integral_mono (Complex.reCLM.integrable_comp ii) (integrable_const _) pt
      _ = 2*Real.pi/W0^2 * μ.real Set.univ := by rw [MeasureTheory.integral_const, smul_eq_mul, mul_comm]
  have ii : Integrable (fun θ => ∫ O, G θ O ∂μ) ν := iG.integral_prod_left
  have e0 : (∫ θ, ∫ O, G θ O ∂μ ∂ν).re = ∫ θ, (∫ O, G θ O ∂μ).re ∂ν := (Complex.reCLM.integral_comp_comm ii).symm
  have e1 : ∫ θ in (0:ℝ)..(2*Real.pi), Real.sin θ^2 * (∫ O : ℝ, 1 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2) ∂μ).re
      = (∫ θ, ∫ O, G θ O ∂μ ∂ν).re := by
    rw [e0, intervalIntegral.integral_of_le h2]
    refine integral_congr_ae (Filter.Eventually.of_forall fun θ => ?_)
    have e : ∫ O, G θ O ∂μ = ((Real.sin θ^2 : ℝ):ℂ) * ∫ O : ℝ, 1 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2) ∂μ := by
      rw [← MeasureTheory.integral_const_mul]
      refine integral_congr_ae (Filter.Eventually.of_forall fun O => ?_)
      show (Real.sin θ : ℂ)^2 / ((O:ℂ)^2 - (((W0*Real.cos θ : ℝ):ℂ) + eta*I)^2) = _
      push_cast; ring
    show _ = (∫ O, G θ O ∂μ).re
    rw [e, Complex.re_ofReal_mul]
  rw [to_angle (chi_cont μ W0 he), e1, swap]
  calc 1/Real.pi * _ ≤ 1/Real.pi * (2*Real.pi/W0^2 * μ.real Set.univ) := mul_le_mul_of_nonneg_left up (by positivity)
    _ = _ := by field_simp

theorem response_bound_alt (μ : Measure ℝ) [IsFiniteMeasure μ] {W0 eta C : ℝ} (hW : 0 < W0) (he : 0 < eta)
    (keep : ∀ w : ℝ, |w| ≤ W0 → C ≤ (∫ O : ℝ, 1 / ((O:ℂ)^2 - ((w:ℂ) + eta*I)^2) ∂μ).re) :
    C ≤ 1 * μ.real Set.univ / W0^2 := by
  have hp := Real.pi_pos
  have cw : Continuous fun x : ℝ => √(1-x^2) := by fun_prop
  have low : ∫ x in (-1:ℝ)..1, √(1-x^2) * C
      ≤ ∫ x in (-1:ℝ)..1, √(1-x^2) * (∫ O : ℝ, 1 / ((O:ℂ)^2 - (((W0*x : ℝ):ℂ) + eta*I)^2) ∂μ).re := by
    refine intervalIntegral.integral_mono_on (by norm_num) ((cw.mul continuous_const).intervalIntegrable _ _)
      ((cw.mul (chi_cont μ W0 he)).intervalIntegrable _ _) fun x hx => ?_
    refine mul_le_mul_of_nonneg_left (keep _ ?_) (Real.sqrt_nonneg _)
    rw [abs_mul, abs_of_pos hW]; exact mul_le_of_le_one_right hW.le (abs_le.2 hx)
  rw [intervalIntegral.integral_mul_const, integral_sqrt_one_sub_sq] at low
  calc C = 2/Real.pi * (Real.pi/2 * C) := by field_simp
    _ ≤ 2/Real.pi * _ := mul_le_mul_of_nonneg_left low (by positivity)
    _ ≤ _ := band_average μ hW he

theorem gap_bound_alt (μ : Measure ℝ) [IsFiniteMeasure μ] {W0 : ℝ} (hW : 0 < W0) (gap : ∀ᵐ O ∂μ, W0 ≤ |O|) :
    ∫ O : ℝ, 1/O^2 ∂μ ≤ μ.real Set.univ / (2*W0^2) := by
  have pt : ∀ᵐ O ∂μ, 1/O^2 ≤ 1/W0^2 := gap.mono fun O h => by
    rw [← sq_abs O]; exact one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ hW.le h 2)
  have ii : Integrable (fun O : ℝ => 1/O^2) μ :=
    Integrable.of_bound (measurable_const.div (measurable_id.pow_const 2)).aestronglyMeasurable (1/W0^2)
      (pt.mono fun O h => by rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]; exact h)
  calc ∫ O : ℝ, 1/O^2 ∂μ ≤ ∫ _O, 1/W0^2 ∂μ := integral_mono_ae ii (integrable_const _) pt
    _ = μ.real Set.univ / W0^2 := by rw [MeasureTheory.integral_const, smul_eq_mul, mul_one_div]

theorem chi_ext_alt {q : ℂ} (h0 : q ≠ 0) (hq : ‖q‖ < 1) :
    ∫ φ in (0:ℝ)..(2*Real.pi), (Real.cos φ : ℂ)^2 / ((Real.cos φ : ℂ)^2 - ((q + q⁻¹)/2)^2) = 2*Real.pi*(1 - (1-q^2)/(1+q^2)) := by
  have hn : ‖-q‖ < 1 := by rwa [norm_neg]
  have hs : 1 - q^2 ≠ 0 := sq_ne hq
  have pt : ∀ φ : ℝ, (Real.cos φ : ℂ)^2 / ((Real.cos φ : ℂ)^2 - ((q + q⁻¹)/2)^2)
      = 1 - ((1+q^2)/2 * (1 - 2*q*(Real.cos φ : ℂ) + q^2)⁻¹ + (1+q^2)/2 * (1 - 2*(-q)*(Real.cos φ : ℂ) + (-q)^2)⁻¹) := by
    intro φ
    have a := den_ne hq φ; have b := den_ne hn φ
    generalize (Real.cos φ : ℂ) = c at a b ⊢
    have e : c^2 - ((q + q⁻¹)/2)^2 = -((1 - 2*q*c + q^2) * (1 - 2*(-q)*c + (-q)^2))/(4*q^2) := by field_simp; ring
    have ne : -((1 - 2*q*c + q^2) * (1 - 2*(-q)*c + (-q)^2))/(4*q^2) ≠ 0 :=
      div_ne_zero (neg_ne_zero.mpr (mul_ne_zero a b)) (mul_ne_zero (by norm_num) (pow_ne_zero 2 h0))
    rw [e, div_eq_iff ne]
    have ia := mul_inv_cancel₀ a; have ib := mul_inv_cancel₀ b
    generalize (1 - 2*q*c + q^2)⁻¹ = A at ia ⊢
    generalize (1 - 2*(-q)*c + (-q)^2)⁻¹ = B at ib ⊢
    field_simp
    linear_combination (-(1+q^2)/1 * (1 - 2*(-q)*c + (-q)^2)) * ia + (-(1+q^2)/1 * (1 - 2*q*c + q^2)) * ib
  have i1 : IntervalIntegrable (fun φ : ℝ => (1+q^2)/2 * (1 - 2*q*(Real.cos φ : ℂ) + q^2)⁻¹) volume 0 (2*Real.pi) :=
    (continuous_const.mul (den_cont hq)).intervalIntegrable _ _
  have i2 : IntervalIntegrable (fun φ : ℝ => (1+q^2)/2 * (1 - 2*(-q)*(Real.cos φ : ℂ) + (-q)^2)⁻¹) volume 0 (2*Real.pi) :=
    (continuous_const.mul (den_cont hn)).intervalIntegrable _ _
  have i0 : IntervalIntegrable (fun _ : ℝ => (1:ℂ)) volume 0 (2*Real.pi) := continuous_const.intervalIntegrable _ _
  rw [intervalIntegral.integral_congr (fun φ _ => pt φ), intervalIntegral.integral_sub i0 (i1.add i2), intervalIntegral.integral_add i1 i2,
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, poisson hq, poisson hn, intervalIntegral.integral_const, neg_sq]
  simp only [sub_zero, Complex.real_smul]
  push_cast; field_simp; ring

theorem sharp_alt {c : ℝ} (hc : c < 3) : ∃ μ : Measure ℝ, IsFiniteMeasure μ ∧ ∃ W0 eta C : ℝ, 0 < W0 ∧ 0 < eta ∧
    (∀ w : ℝ, |w| ≤ W0 → C ≤ (∫ O : ℝ, 1 / ((O:ℂ)^2 - ((w:ℂ) + eta*I)^2) ∂μ).re) ∧ c * μ.real Set.univ / W0^2 < C := by
  obtain ⟨fin, mass⟩ := ext_mass
  obtain ⟨a, ha, ha2, hac⟩ : ∃ a : ℝ, 0 < a ∧ a ≤ 1/2 ∧ a ≤ (2-c)/8 :=
    ⟨min (1/2) ((2-c)/8), lt_min (by norm_num) (by linarith), min_le_left _ _, min_le_right _ _⟩
  have hp := Real.pi_pos
  have h1a : 0 < 1 - a := by linarith
  have hs : (Real.sqrt (1-a))^2 = 1 - a := Real.sq_sqrt h1a.le
  have a4 : 0 < a^4/4 := by positivity
  have a41 : a^4/4 ≤ 1 := by have : a^4 ≤ 1 := pow_le_one₀ ha.le (by linarith); linarith
  refine ⟨ext, fin, Real.sqrt (1-a), a^4/4, 2*Real.pi*(1-a), Real.sqrt_pos.mpr h1a, a4, ?_, ?_⟩
  · intro w hw
    have hw2 : w^2 ≤ 1 - a := by rw [← hs, ← sq_abs w]; exact pow_le_pow_left₀ (abs_nonneg w) hw 2
    have im : ((w:ℂ) + ((a^4/4 : ℝ):ℂ)*I).im ≠ 0 := by
      rw [Complex.add_im, Complex.ofReal_im, zero_add, Complex.im_ofReal_mul, Complex.I_im, mul_one]; exact a4.ne'
    obtain ⟨q, h0, hq, hZ⟩ := exists_root im
    have hq2 : 1 - q^2 ≠ 0 := sq_ne hq
    have val : ∫ O : ℝ, 1 / ((O:ℂ)^2 - ((w:ℂ) + ((a^4/4 : ℝ):ℂ)*I)^2) ∂ext = 2*Real.pi*(1 - (1+q^2)/(1-q^2)) := by
      rw [ext_integral (g := fun O : ℝ => 1 / ((O:ℂ)^2 - ((w:ℂ) + ((a^4/4 : ℝ):ℂ)*I)^2)) (by fun_prop), ← chi_ext h0 hq, hZ]
      exact intervalIntegral.integral_congr fun φ _ => by simp only [mul_one_div]
    have psq : ((1+q^2)/(1-q^2))^2 = ((w:ℂ) + ((a^4/4 : ℝ):ℂ)*I)^2/(((w:ℂ) + ((a^4/4 : ℝ):ℂ)*I)^2 - 1) := by
      rw [← hZ]
      have e : ((q + q⁻¹)/2)^2 - 1 = (1-q^2)^2/(4*q^2) := by field_simp; ring
      rw [e]; field_simp; ring
    obtain ⟨e1, e2⟩ := edge ha hw2 a4 a41
    have pr : ((1+q^2)/(1-q^2)).re ≤ a := by
      apply re_small ha
      · rw [psq]; refine e1.trans ?_
        rw [div_le_iff₀ (by positivity)]
        have : a^4 ≤ 1 := pow_le_one₀ ha.le (by linarith)
        nlinarith [pow_pos ha 4, pow_pos ha 2]
      · rw [psq]; refine e2.trans ?_
        rw [div_le_iff₀ (by positivity)]; nlinarith [pow_pos ha 8]
    rw [val]
    have : (2*(Real.pi:ℂ)*(1 - (1+q^2)/(1-q^2))).re = 2*Real.pi*(1 - ((1+q^2)/(1-q^2)).re) := by
      rw [show (2*(Real.pi:ℂ)) = ((2*Real.pi : ℝ):ℂ) by push_cast; ring, Complex.re_ofReal_mul, Complex.sub_re, Complex.one_re]
    rw [this]
    exact mul_le_mul_of_nonneg_left (by linarith) (by positivity)
  · rw [mass, hs, div_lt_iff₀ h1a]
    have : c < 2*(1-a)*(1-a) := by nlinarith [sq_nonneg a]
    nlinarith

theorem density_form_alt {rho nu1 D W eps G4 : ℝ} (hD : 0 < D) (hW : 0 < W) (hG : 0 < G4)
    (h : (1 - eps) * (nu1 * D / G4) ≤ 2 * (rho * D) / W^2) : (1 - eps) * nu1 * W^2 / G4 ≤ rho := by
  rw [le_div_iff₀ (by positivity)] at h
  rw [div_le_iff₀ (by positivity)]
  have e : (1 - eps) * (nu1 * D / G4) * W^2 = ((1 - eps) * nu1 * W^2 / G4) * D := by ring
  rw [e] at h
  have h2 : (1 - eps) * nu1 * W^2 / G4 ≤ 2 * rho := le_of_mul_le_mul_right (by linarith) hD
  rw [div_le_iff₀ hG] at h2; linarith

theorem time_reading_alt {nu1 eps G4 rho0 tg tx : ℝ} (hG : 0 < G4) (hr : 0 < rho0) (hx : 0 < tx) (hg : tg^2 = 1/(G4*rho0)) :
    (1 - eps) * nu1 * (1/tx)^2 / (2 * G4) / rho0 = (1 - eps) * nu1 / 3 * (tg/tx)^2 := by
  rw [div_pow tg, hg]; field_simp

theorem globe_alt {l : ℝ} (hl : 1 < l) : 4 * (l / (8/3 * (l*(l-1)/(2*l+1)))) / (2*l+1) = 3/(2*l) := by
  have a : l ≠ 0 := by linarith
  have b : l - 1 ≠ 0 := by linarith
  have c : 2*l+1 ≠ 0 := by linarith
  field_simp; ring

end NWT1N
#print axioms NWT1N.poisson_alt
#print axioms NWT1N.semicircle_alt
#print axioms NWT1N.mode_integral_alt
#print axioms NWT1N.exists_root_alt
#print axioms NWT1N.kernel_value_alt
#print axioms NWT1N.kernel_range_alt
#print axioms NWT1N.mode_value_alt
#print axioms NWT1N.mode_le_alt
#print axioms NWT1N.to_angle_alt
#print axioms NWT1N.band_average_alt
#print axioms NWT1N.response_bound_alt
#print axioms NWT1N.gap_bound_alt
#print axioms NWT1N.chi_ext_alt
#print axioms NWT1N.sharp_alt
#print axioms NWT1N.density_form_alt
#print axioms NWT1N.time_reading_alt
#print axioms NWT1N.globe_alt
