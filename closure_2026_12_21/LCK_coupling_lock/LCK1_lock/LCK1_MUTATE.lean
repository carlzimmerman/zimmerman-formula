import Mathlib

/-!
# LCK1 WRONG TWINS (each must fail): the lock of dark energy to a0^2, and what sets its value

Units c = 1, 8 pi G = 1.  The law's scale is a = s * f, with s its overall size and f the s-free part.
r = (dark energy)/a^2 = 8 pi/kappa^2.  Criteria: ../FROZEN_CRITERIA.md section 1.

L1 (free-coefficient escape).  Premise, stated in words and not proved here: the background equations see s only
through the combinations q_i = c_i s^(p_i), i = 1..n, p_i an integer, each c_i a free coupling (n = 0 is SHO33's T2
class, where s appears nowhere but in the law term).  Then the attractor is a function of q, and r = R(attractor)/s^2.
L2 (forgetting against lag).  A linear lock y' = -Gamma (y - y*(t)) with a target moving at speed v.

Lean certifies that conclusions follow from premises.  It does not certify the premises.
-/

open Real Filter Topology

noncomputable section
namespace LCK1_MUTATE

/-! ## L1: a lock whose second appearance of s carries a free coefficient -/

variable {n : ℕ} {X : Type*}

/-- The combinations through which the background sees s: q_i = c_i s^(p_i). -/
def comb (p : Fin n → ℤ) (s : ℝ) (c : Fin n → ℝ) : Fin n → ℝ := fun i => c i * s ^ (p i)

/-- The locked ratio: R at the attractor, divided by s^2. -/
def locked (p : Fin n → ℤ) (att : (Fin n → ℝ) → X) (R : X → ℝ) (s : ℝ) (c : Fin n → ℝ) : ℝ :=
  R (att (comb p s c)) / s ^ 2

/-- The orbit: s goes to l s and each coefficient to c_i l^(-p_i). -/
def shift (p : Fin n → ℤ) (l : ℝ) (c : Fin n → ℝ) : Fin n → ℝ := fun i => c i * l ^ (-(p i))

/-- WRONG TWIN 1: the coefficient moves with +p. -/
def shiftW (p : Fin n → ℤ) (l : ℝ) (c : Fin n → ℝ) : Fin n → ℝ := fun i => c i * l ^ (p i)

/-- Along the orbit the background (and so the attractor) is the same. -/
theorem twin1 (p : Fin n → ℤ) {l : ℝ} (hl : 0 < l) (s : ℝ) (c : Fin n → ℝ) :
    comb p (l * s) (shiftW p l c) = comb p s c := by
  funext i
  have h : l ^ (p i) ≠ 0 := zpow_ne_zero _ hl.ne'
  simp only [comb, shiftW]
  rw [mul_zpow, zpow_neg, mul_assoc, ← mul_assoc _ (l ^ p i), inv_mul_cancel₀ h, one_mul]

theorem orbit_same_background (p : Fin n → ℤ) {l : ℝ} (hl : 0 < l) (s : ℝ) (c : Fin n → ℝ) :
    comb p (l * s) (shift p l c) = comb p s c := by
  funext i
  have h : l ^ (p i) ≠ 0 := zpow_ne_zero _ hl.ne'
  simp only [comb, shift]
  rw [mul_zpow, zpow_neg, mul_assoc, ← mul_assoc _ (l ^ p i), inv_mul_cancel₀ h, one_mul]

/-- Along the orbit the locked ratio is divided by l^2. -/
theorem orbit_scales_ratio (p : Fin n → ℤ) (att : (Fin n → ℝ) → X) (R : X → ℝ) {l : ℝ} (hl : 0 < l)
    (s : ℝ) (c : Fin n → ℝ) :
    locked p att R (l * s) (shift p l c) = locked p att R s c / l ^ 2 := by
  unfold locked
  rw [orbit_same_background p hl s c, mul_pow, div_div, mul_comm (l ^ 2)]

/-- Every positive value of r is the locked value of some member of the class, with the same history. -/
theorem every_ratio_reached (p : Fin n → ℤ) (att : (Fin n → ℝ) → X) (R : X → ℝ) {s0 : ℝ} (hs0 : 0 < s0)
    (c0 : Fin n → ℝ) (hR : 0 < R (att (comb p s0 c0))) {r : ℝ} (hr : 0 < r) :
    ∃ s c, 0 < s ∧ comb p s c = comb p s0 c0 ∧ locked p att R s c = r := by
  set L := locked p att R s0 c0 with hLdef
  have hL : 0 < L := div_pos hR (pow_pos hs0 2)
  set l := Real.sqrt (L / r) with hldef
  have hl : 0 < l := Real.sqrt_pos.mpr (div_pos hL hr)
  have hl2 : l ^ 2 = L / r := Real.sq_sqrt (div_pos hL hr).le
  refine ⟨l * s0, shift p l c0, mul_pos hl hs0, orbit_same_background p hl s0 c0, ?_⟩
  rw [orbit_scales_ratio p att R hl s0 c0, ← hLdef, hl2]
  field_simp

/-- So no pure number is locked across the class: r is a coupling. -/
theorem no_pure_number (p : Fin n → ℤ) (att : (Fin n → ℝ) → X) (R : X → ℝ) {s0 : ℝ} (hs0 : 0 < s0)
    (c0 : Fin n → ℝ) (hR : 0 < R (att (comb p s0 c0))) (rstar : ℝ) :
    ¬ (∀ s c, 0 < s → locked p att R s c = rstar) := by
  intro h
  have hL : 0 < locked p att R s0 c0 := div_pos hR (pow_pos hs0 2)
  have h2 := orbit_scales_ratio p att R (show (0:ℝ) < 2 by norm_num) s0 c0
  rw [h _ _ (by positivity), h _ _ hs0] at h2
  rw [h _ _ hs0] at hL
  nlinarith

/-- Sharpness: with the coefficient held fixed, a pure number can be locked (one combination, p = 2, c = 1). -/
theorem fixed_coefficient_can_lock {K : ℝ} :
    ∀ s : ℝ, 0 < s →
      locked (n := 1) (fun _ => (2 : ℤ)) (fun q => q 0) (fun x => K * x) s (fun _ => 1) = K := by
  intro s hs
  simp only [locked, comb, zpow_two, one_mul]
  field_simp

/-! ## L2: forgetting the start against lagging the target -/

/-- Solution of y' = -Gamma (y - (ys0 + v t)) with y(0) = y0. -/
def ysol (Γ y0 ys0 v : ℝ) (t : ℝ) : ℝ := ys0 + v * t - v / Γ + (y0 - ys0 + v / Γ) * Real.exp (-(Γ * t))

theorem ysol_start (Γ y0 ys0 v : ℝ) : ysol Γ y0 ys0 v 0 = y0 := by
  simp [ysol]

theorem ysol_solves {Γ : ℝ} (hΓ : Γ ≠ 0) (y0 ys0 v t : ℝ) :
    HasDerivAt (ysol Γ y0 ys0 v) (-Γ * (ysol Γ y0 ys0 v t - (ys0 + v * t))) t := by
  have h1 : HasDerivAt (fun t : ℝ => ys0 + v * t - v / Γ) v t := by
    simpa using (((hasDerivAt_id t).const_mul v).const_add ys0).sub_const (v / Γ)
  have h2 : HasDerivAt (fun t : ℝ => Real.exp (-(Γ * t))) (Real.exp (-(Γ * t)) * (-(Γ * 1))) t :=
    (((hasDerivAt_id t).const_mul Γ).neg).exp
  have h3 := h1.add (h2.const_mul (y0 - ys0 + v / Γ))
  refine HasDerivAt.congr_deriv (f := ysol Γ y0 ys0 v) h3 ?_
  simp only [ysol]; field_simp; ring

/-- The start is forgotten; what is left is a constant lag v / Gamma behind the target. -/
theorem lag_limit {Γ : ℝ} (hΓ : 0 < Γ) (y0 ys0 v : ℝ) :
    Tendsto (fun t => ysol Γ y0 ys0 v t - (ys0 + v * t)) atTop (𝓝 (-(v / Γ))) := by
  have he : Tendsto (fun t : ℝ => Real.exp (-(Γ * t))) atTop (𝓝 0) :=
    Real.tendsto_exp_neg_atTop_nhds_zero.comp (tendsto_id.const_mul_atTop hΓ)
  have e : (fun t => ysol Γ y0 ys0 v t - (ys0 + v * t)) =
      fun t => -(v / Γ) + (y0 - ys0 + v / Γ) * Real.exp (-(Γ * t)) := by
    funext t; simp only [ysol]; ring
  rw [e]
  simpa using (he.const_mul (y0 - ys0 + v / Γ)).const_add (-(v / Γ))

/-- If the start's memory at t0 is at most m, the lag is at most |v| t0 / ln(1/m). -/
theorem lag_bound {Γ t0 m v : ℝ} (hΓ : 0 < Γ) (hm0 : 0 < m) (hm1 : m < 1)
    (hmem : Real.exp (-(Γ * t0)) ≤ m) : |v| / Γ ≤ |v| * t0 / Real.log (1 / m) := by
  have hL : 0 < Real.log (1 / m) := Real.log_pos (one_lt_one_div hm0 hm1)
  have h1 : -(Γ * t0) ≤ Real.log m := by
    have := Real.log_le_log (Real.exp_pos _) hmem
    rwa [Real.log_exp] at this
  have hkey : Real.log (1 / m) ≤ Γ * t0 := by
    rw [one_div, Real.log_inv]; linarith
  rw [div_le_div_iff₀ hΓ hL]
  nlinarith [mul_le_mul_of_nonneg_left hkey (abs_nonneg v)]



/-- WRONG TWIN 2: the ratio divided by l, not l^2. -/
theorem twin2 (p : Fin n → ℤ) (att : (Fin n → ℝ) → X) (R : X → ℝ) {l : ℝ} (hl : 0 < l)
    (s : ℝ) (c : Fin n → ℝ) :
    locked p att R (l * s) (shift p l c) = locked p att R s c / l := by
  unfold locked
  rw [orbit_same_background p hl s c, mul_pow, div_div, mul_comm (l ^ 2)]

/-- WRONG TWIN 3: every ratio reached with the coefficient held fixed. -/
theorem twin3 (p : Fin n → ℤ) (att : (Fin n → ℝ) → X) (R : X → ℝ) {s0 : ℝ} (hs0 : 0 < s0)
    (c0 : Fin n → ℝ) (hR : 0 < R (att (comb p s0 c0))) {r : ℝ} (hr : 0 < r) :
    ∃ s, 0 < s ∧ comb p s c0 = comb p s0 c0 ∧ locked p att R s c0 = r := by
  set L := locked p att R s0 c0 with hLdef
  have hL : 0 < L := div_pos hR (pow_pos hs0 2)
  set l := Real.sqrt (L / r) with hldef
  have hl : 0 < l := Real.sqrt_pos.mpr (div_pos hL hr)
  have hl2 : l ^ 2 = L / r := Real.sq_sqrt (div_pos hL hr).le
  refine ⟨l * s0, mul_pos hl hs0, orbit_same_background p hl s0 c0, ?_⟩
  rw [orbit_scales_ratio p att R hl s0 c0, ← hLdef, hl2]
  field_simp

/-- WRONG TWIN 4: no pure number, without asking R > 0. -/
theorem twin4 (p : Fin n → ℤ) (att : (Fin n → ℝ) → X) (R : X → ℝ) {s0 : ℝ} (hs0 : 0 < s0)
    (c0 : Fin n → ℝ) (rstar : ℝ) :
    ¬ (∀ s c, 0 < s → locked p att R s c = rstar) := by
  intro h
  have h2 := orbit_scales_ratio p att R (show (0:ℝ) < 2 by norm_num) s0 c0
  rw [h _ _ (by positivity), h _ _ hs0] at h2
  nlinarith

/-- WRONG TWIN 5: the fixed-coefficient model locks 2 K. -/
theorem twin5 {K : ℝ} :
    ∀ s : ℝ, 0 < s →
      locked (n := 1) (fun _ => (2 : ℤ)) (fun q => q 0) (fun x => K * x) s (fun _ => 1) = 2 * K := by
  intro s hs
  simp only [locked, comb, zpow_two, one_mul]
  field_simp

/-- WRONG TWIN 6: the solution starts at the target. -/
theorem twin6 (Γ y0 ys0 v : ℝ) : ysol Γ y0 ys0 v 0 = ys0 := by
  simp [ysol]

/-- WRONG TWIN 7: the lock pushes away from the target. -/
theorem twin7 {Γ : ℝ} (hΓ : Γ ≠ 0) (y0 ys0 v t : ℝ) :
    HasDerivAt (ysol Γ y0 ys0 v) (Γ * (ysol Γ y0 ys0 v t - (ys0 + v * t))) t := by
  have h1 : HasDerivAt (fun t : ℝ => ys0 + v * t - v / Γ) v t := by
    simpa using (((hasDerivAt_id t).const_mul v).const_add ys0).sub_const (v / Γ)
  have h2 : HasDerivAt (fun t : ℝ => Real.exp (-(Γ * t))) (Real.exp (-(Γ * t)) * (-(Γ * 1))) t :=
    (((hasDerivAt_id t).const_mul Γ).neg).exp
  have h3 := h1.add (h2.const_mul (y0 - ys0 + v / Γ))
  refine HasDerivAt.congr_deriv (f := ysol Γ y0 ys0 v) h3 ?_
  simp only [ysol]; field_simp; ring

/-- WRONG TWIN 8: the lag has the other sign. -/
theorem twin8 {Γ : ℝ} (hΓ : 0 < Γ) (y0 ys0 v : ℝ) :
    Tendsto (fun t => ysol Γ y0 ys0 v t - (ys0 + v * t)) atTop (𝓝 (v / Γ)) := by
  have he : Tendsto (fun t : ℝ => Real.exp (-(Γ * t))) atTop (𝓝 0) :=
    Real.tendsto_exp_neg_atTop_nhds_zero.comp (tendsto_id.const_mul_atTop hΓ)
  have e : (fun t => ysol Γ y0 ys0 v t - (ys0 + v * t)) =
      fun t => -(v / Γ) + (y0 - ys0 + v / Γ) * Real.exp (-(Γ * t)) := by
    funext t; simp only [ysol]; ring
  rw [e]
  simpa using (he.const_mul (y0 - ys0 + v / Γ)).const_add (-(v / Γ))

/-- WRONG TWIN 9: forgetting forces a lag at least |v| t0 / ln(1/m). -/
theorem twin9 {Γ t0 m v : ℝ} (hΓ : 0 < Γ) (hm0 : 0 < m) (hm1 : m < 1)
    (hmem : Real.exp (-(Γ * t0)) ≤ m) : |v| * t0 / Real.log (1 / m) ≤ |v| / Γ := by
  have hL : 0 < Real.log (1 / m) := Real.log_pos (one_lt_one_div hm0 hm1)
  have h1 : -(Γ * t0) ≤ Real.log m := by
    have := Real.log_le_log (Real.exp_pos _) hmem
    rwa [Real.log_exp] at this
  have hkey : Real.log (1 / m) ≤ Γ * t0 := by
    rw [one_div, Real.log_inv]; linarith
  rw [div_le_div_iff₀ hL hΓ]
  nlinarith [mul_le_mul_of_nonneg_left hkey (abs_nonneg v)]

end LCK1_MUTATE
