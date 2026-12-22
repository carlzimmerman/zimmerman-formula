/-
MBF15: the jump of the charge's acceleration at a layer of charge in form B (mu_K = 0, mu(x) = x/(1+x)).
F(E) = (1 - mu(|E|/a0)) E = a0 E / (a0 + |E|) is the hold equation's flux, G(E) = mu(|E|/a0) E = E |E| / (a0 + |E|).
Premises, visible as hypotheses: Poisson's jump [d_n phi] = 4 pi G sigma and the hold equation's jump [F(E_n)] = 4 pi G sigma
at a sheet with no baryons (V3_FULL_PICTURE lines 23-30, with J_Y = mu - 1); the charge's acceleration a = -grad phi + grad Xi.
Lean certifies that the conclusions follow, not the premises.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/MBF_moving_body_form_b/MBF15_layer_jump/MBF15.lean
-/
import Mathlib

namespace MBF15

noncomputable def F (a0 E : ℝ) : ℝ := a0 * E / (a0 + |E|)
noncomputable def G (a0 E : ℝ) : ℝ := E * |E| / (a0 + |E|)

/-- The split E = F(E) + G(E). -/
theorem split (a0 E : ℝ) (ha : 0 < a0) : F a0 E + G a0 E = E := by
  unfold F G
  have h : 0 < a0 + |E| := by positivity
  field_simp

/-- Step 1: the jump identity. a = -dphi + E on each side; Poisson and the hold equation give the same jump s. -/
theorem jump (a0 Ein Eout pin pout s : ℝ) (ha : 0 < a0)
    (hP : pout - pin = s) (hH : F a0 Eout - F a0 Ein = s) :
    (-pout + Eout) - (-pin + Ein) = G a0 Eout - G a0 Ein := by
  have h1 := split a0 Eout ha
  have h2 := split a0 Ein ha
  linarith

/-- F is strictly increasing. -/
theorem F_strictMono (a0 : ℝ) (ha : 0 < a0) : StrictMono (F a0) := by
  intro x y hxy
  unfold F
  have hx : 0 < a0 + |x| := by positivity
  have hy : 0 < a0 + |y| := by positivity
  rw [div_lt_div_iff₀ hx hy]
  rcases le_or_gt 0 x with h0x | h0x <;> rcases le_or_gt 0 y with h0y | h0y
  · rw [abs_of_nonneg h0x, abs_of_nonneg h0y]; nlinarith [mul_pos ha ha]
  · linarith
  · rw [abs_of_neg h0x, abs_of_nonneg h0y]
    nlinarith [mul_nonneg (mul_nonneg ha.le h0y) (by linarith : (0:ℝ) ≤ a0 + -x),
      mul_pos (mul_pos ha (neg_pos.mpr h0x)) (by linarith : (0:ℝ) < a0 + y)]
  · rw [abs_of_neg h0x, abs_of_neg h0y]; nlinarith [mul_pos ha ha]

/-- G is strictly increasing. -/
theorem G_strictMono (a0 : ℝ) (ha : 0 < a0) : StrictMono (G a0) := by
  intro x y hxy
  unfold G
  have hx : 0 < a0 + |x| := by positivity
  have hy : 0 < a0 + |y| := by positivity
  rw [div_lt_div_iff₀ hx hy]
  rcases le_or_gt 0 x with h0x | h0x <;> rcases le_or_gt 0 y with h0y | h0y
  · rw [abs_of_nonneg h0x, abs_of_nonneg h0y]
    nlinarith [mul_nonneg h0x h0y, mul_pos ha (sub_pos.mpr hxy), mul_nonneg (mul_nonneg h0x h0y) (sub_pos.mpr hxy).le]
  · linarith
  · rw [abs_of_neg h0x, abs_of_nonneg h0y]
    nlinarith [mul_pos (neg_pos.mpr h0x) (neg_pos.mpr h0x), mul_nonneg h0y h0y]
  · rw [abs_of_neg h0x, abs_of_neg h0y]
    have hxy2 : y * y < x * x := by nlinarith
    nlinarith [mul_pos (neg_pos.mpr h0x) (neg_pos.mpr h0y), mul_pos ha (sub_pos.mpr hxy2),
      mul_pos (mul_pos (neg_pos.mpr h0x) (neg_pos.mpr h0y)) (sub_pos.mpr hxy)]

/-- Step 3: the jump in the acceleration vanishes only where the sheet carries no charge (4 pi G > 0). -/
theorem jump_zero_iff (a0 Ein Eout pin pout s : ℝ) (ha : 0 < a0)
    (hP : pout - pin = s) (hH : F a0 Eout - F a0 Ein = s) :
    (-pout + Eout) - (-pin + Ein) = 0 ↔ s = 0 := by
  rw [jump a0 Ein Eout pin pout s ha hP hH]
  constructor
  · intro h
    have hE : Eout = Ein := (G_strictMono a0 ha).injective (by linarith)
    rw [← hH, hE]; ring
  · intro h
    have hE : Eout = Ein := (F_strictMono a0 ha).injective (by linarith)
    rw [hE]; ring

/-- Step 3: sign of the jump equals the sign of the sheet's charge. -/
theorem jump_pos_iff (a0 Ein Eout pin pout s : ℝ) (ha : 0 < a0)
    (hP : pout - pin = s) (hH : F a0 Eout - F a0 Ein = s) :
    0 < (-pout + Eout) - (-pin + Ein) ↔ 0 < s := by
  rw [jump a0 Ein Eout pin pout s ha hP hH, ← hH, sub_pos, sub_pos]
  exact ⟨fun h => (F_strictMono a0 ha) ((G_strictMono a0 ha).lt_iff_lt.mp h),
         fun h => (G_strictMono a0 ha) ((F_strictMono a0 ha).lt_iff_lt.mp h)⟩

/-- Step 4: inside a thick one-signed layer the flux F, hence E, runs monotonically between the two sides, and the
acceleration a = G(E) - K of every interior element lies strictly between the two sides' values. -/
theorem between (a0 Ein Eout E K : ℝ) (ha : 0 < a0) (h1 : Ein < E) (h2 : E < Eout) :
    G a0 Ein - K < G a0 E - K ∧ G a0 E - K < G a0 Eout - K := by
  constructor
  · linarith [G_strictMono a0 ha h1]
  · linarith [G_strictMono a0 ha h2]

/-- Step 4, mass-weighted: a weighted mean of two values strictly between a_in and a_out lies strictly between. -/
theorem mean_between (ain aout u v w : ℝ) (hw0 : 0 < w) (hw1 : w < 1)
    (hu1 : ain < u) (hu2 : u < aout) (hv1 : ain < v) (hv2 : v < aout) :
    ain < w * u + (1 - w) * v ∧ w * u + (1 - w) * v < aout := by
  constructor <;> nlinarith

/-- Step 6: the hold flux saturates, |F(E)| < a0, so a layer needing |F_out| >= a0 cannot be sourced. -/
theorem F_bound (a0 E : ℝ) (ha : 0 < a0) : |F a0 E| < a0 := by
  unfold F
  have h : 0 < a0 + |E| := by positivity
  rw [abs_div, abs_mul, abs_of_pos ha, abs_of_pos h, div_lt_iff₀ h]
  nlinarith

/-- Step 6 arithmetic: with F_in = a0 x/(1+x) and F_out = F_in - 3 x a0 c/(1+x) (layer of MBF4, mu = x/(1+x)),
F_out < a0 iff c > -1/(3x) (far side, x > 0). -/
theorem far_side (x c : ℝ) (hx : 0 < x) :
    x * (1 - 3 * c) / (1 + x) < 1 ↔ -1 / (3 * x) < c := by
  have h1 : 0 < 1 + x := by linarith
  rw [div_lt_one h1, div_lt_iff₀ (by positivity : (0:ℝ) < 3 * x)]
  constructor <;> intro h <;> nlinarith

/-- Step 6 arithmetic, host side: F_out > -a0 iff c < (1 + 2x)/(3x). -/
theorem host_side (x c : ℝ) (hx : 0 < x) :
    -1 < x * (1 - 3 * c) / (1 + x) ↔ c < (1 + 2 * x) / (3 * x) := by
  have h1 : 0 < 1 + x := by linarith
  rw [lt_div_iff₀ h1, lt_div_iff₀ (by positivity : (0:ℝ) < 3 * x)]
  constructor <;> intro h <;> nlinarith

/-- Step 5 (deep limit), the l = 0 and l = 1 harmonics outside a sphere of radius R: Cauchy data u(R) = A R c + C0,
u_r(R) = A c fix u = A r c + C0 (no decaying parts), so a = grad(Xi - phi) = A throughout a charge-free gap. -/
theorem gap_l1 (R A a1 b1 : ℝ) (hR : 0 < R)
    (hv : a1 * R + b1 / R ^ 2 = A * R) (hd : a1 - 2 * b1 / R ^ 3 = A) : b1 = 0 ∧ a1 = A := by
  have hR2 : R ^ 2 ≠ 0 := by positivity
  have hR3 : R ^ 3 ≠ 0 := by positivity
  field_simp at hv hd
  constructor <;> nlinarith [pow_pos hR 3, pow_pos hR 2]

theorem gap_l0 (R C0 a0' b0 : ℝ) (hR : 0 < R)
    (hv : a0' + b0 / R = C0) (hd : -b0 / R ^ 2 = 0) : b0 = 0 ∧ a0' = C0 := by
  have hR2 : R ^ 2 ≠ 0 := by positivity
  have hb : b0 = 0 := by
    have := hd; field_simp at this; linarith
  exact ⟨hb, by rw [hb] at hv; simpa using hv⟩

end MBF15

#print axioms MBF15.split
#print axioms MBF15.jump
#print axioms MBF15.F_strictMono
#print axioms MBF15.G_strictMono
#print axioms MBF15.jump_zero_iff
#print axioms MBF15.jump_pos_iff
#print axioms MBF15.between
#print axioms MBF15.mean_between
#print axioms MBF15.F_bound
#print axioms MBF15.far_side
#print axioms MBF15.host_side
#print axioms MBF15.gap_l1
#print axioms MBF15.gap_l0
