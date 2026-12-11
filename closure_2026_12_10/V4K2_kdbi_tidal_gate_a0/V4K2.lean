import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Algebra.BigOperators.Fin

/-!
# V4K2 — sign and degree statements of the v4-KDBI tidal gate W(T) = 1/(1 + T/T_V^2)

Lane V4K2, criteria `FROZEN_CRITERIA.md` section 2 (L1-L6).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Conventions: `Tinv R = (sum_ij R_ij^2)/6` is the tidal invariant T in units with c = 1 (the factor c^4 > 0 changes
no sign); tau = T / T_V^2; `Wt tau = (1 + tau)⁻¹`; `Wg V T = Wt (T / V^2)` with V = T_V.

L1 T >= 0. L2 0 < W <= 1, W antitone, W >= 1 - tau. L3 the point-mass identity sum (3 n n - delta)^2 = 6 and
tau = (r_V/r)^6. L4 the MOND-regime bound. L5 W' and W'' as derivatives, their signs, the second-variation identity
W' + 2 f T W'' = (4 f tau/(1+tau) - 1)/(V^2 (1+tau)^2), its sign at the TT projection f = 3/4 (computed for the
point-mass tide), stability for tau < 1/3 at any f <= 1. L6 the k^4 dispersion has unbounded growth rate.
-/

namespace V4K2

open Finset

/-- L1 object: the tidal invariant (c = 1). -/
noncomputable def Tinv (R : Fin 3 → Fin 3 → ℝ) : ℝ := (∑ i, ∑ j, R i j ^ 2) / 6

/-- L1: the tidal invariant is non-negative for every real 3x3 R. -/
theorem Tinv_nonneg (R : Fin 3 → Fin 3 → ℝ) : 0 ≤ Tinv R := by
  unfold Tinv
  have : 0 ≤ ∑ i, ∑ j, R i j ^ 2 :=
    Finset.sum_nonneg (fun i _ => Finset.sum_nonneg (fun j _ => sq_nonneg (R i j)))
  linarith [this]

/-- The gate as a function of tau. -/
noncomputable def Wt (τ : ℝ) : ℝ := (1 + τ)⁻¹

/-- The gate as a function of T at scale V = T_V. -/
noncomputable def Wg (V T : ℝ) : ℝ := Wt (T / V ^ 2)

/-- L2a -/
theorem Wt_pos {τ : ℝ} (h : 0 ≤ τ) : 0 < Wt τ := by
  unfold Wt; exact inv_pos.mpr (by linarith)

/-- L2b -/
theorem Wt_le_one {τ : ℝ} (h : 0 ≤ τ) : Wt τ ≤ 1 := by
  unfold Wt; exact inv_le_one_of_one_le₀ (by linarith)

/-- L2c: antitone. -/
theorem Wt_antitone {τ₁ τ₂ : ℝ} (h1 : 0 ≤ τ₁) (h12 : τ₁ ≤ τ₂) : Wt τ₂ ≤ Wt τ₁ := by
  unfold Wt
  exact inv_anti₀ (by linarith) (by linarith)

/-- L2d: W >= 1 - tau. -/
theorem Wt_ge {τ : ℝ} (h : 0 ≤ τ) : 1 - τ ≤ Wt τ := by
  unfold Wt
  have hp : 0 < 1 + τ := by linarith
  rw [← one_div, le_div_iff₀ hp]
  nlinarith [sq_nonneg τ]

/-- L3a: the vacuum point-mass tide, sum_ij (3 n_i n_j - delta_ij)^2 = 6 for a unit vector n. -/
theorem pointmass_sum (n : Fin 3 → ℝ) (hn : n 0 ^ 2 + n 1 ^ 2 + n 2 ^ 2 = 1) :
    (∑ i : Fin 3, ∑ j : Fin 3, (3 * n i * n j - if i = j then (1 : ℝ) else 0) ^ 2) = 6 := by
  simp only [Fin.sum_univ_three, Fin.isValue]
  simp only [show (0 : Fin 3) ≠ 1 by decide, show (0 : Fin 3) ≠ 2 by decide, show (1 : Fin 3) ≠ 0 by decide,
    show (1 : Fin 3) ≠ 2 by decide, show (2 : Fin 3) ≠ 0 by decide, show (2 : Fin 3) ≠ 1 by decide, ite_true, ite_false]
  linear_combination (9 * (n 0 ^ 2 + n 1 ^ 2 + n 2 ^ 2) + 3) * hn

/-- L3b: with T = (G M / r^3)^2 and r_V^3 T_V = G M, tau = (r_V / r)^6. -/
theorem tau_pointmass {GM r rV V : ℝ} (hr : 0 < r) (hV : 0 < V) (hrV : rV ^ 3 * V = GM) :
    (GM / r ^ 3) ^ 2 / V ^ 2 = (rV / r) ^ 6 := by
  subst hrV
  field_simp
  try ring

/-- L4: MOND-regime bound. With the point-mass tide t = g / r and 0 <= g <= a0, W >= 1 - (a0/(r T_V))^2. -/
theorem mond_regime_bound {g a0 r V : ℝ} (hg : 0 ≤ g) (hga : g ≤ a0) (hr : 0 < r) (hV : 0 < V) :
    1 - (a0 / (r * V)) ^ 2 ≤ Wt ((g / r / V) ^ 2) := by
  have hrv : 0 < r * V := mul_pos hr hV
  have e : g / r / V = g / (r * V) := by rw [div_div]
  have h1 : g / (r * V) ≤ a0 / (r * V) := div_le_div_of_nonneg_right hga hrv.le
  have h0 : 0 ≤ g / (r * V) := div_nonneg hg hrv.le
  have hsq : (g / (r * V)) ^ 2 ≤ (a0 / (r * V)) ^ 2 := pow_le_pow_left₀ h0 h1 2
  have := Wt_ge (sq_nonneg (g / r / V))
  rw [e] at this ⊢
  linarith

/-- L5a: W' as a derivative. -/
theorem hasDerivAt_W {V T : ℝ} (_hV : V ≠ 0) (h : 1 + T / V ^ 2 ≠ 0) :
    HasDerivAt (fun T => Wg V T) (-(1 / V ^ 2) / (1 + T / V ^ 2) ^ 2) T := by
  have hf : HasDerivAt (fun T : ℝ => 1 + T / V ^ 2) (1 / V ^ 2) T :=
    ((hasDerivAt_id' T).div_const (V ^ 2)).const_add 1
  have hd := (hasDerivAt_const T (1 : ℝ)).div hf h
  have e : (fun T => Wg V T) = fun y => 1 / (1 + y / V ^ 2) := by
    funext y; simp [Wg, Wt]
  rw [e]
  refine hd.congr_deriv ?_
  ring

/-- W' as a closed form. -/
noncomputable def W1 (V T : ℝ) : ℝ := -(1 / V ^ 2) / (1 + T / V ^ 2) ^ 2

/-- W'' as a closed form. -/
noncomputable def W2 (V T : ℝ) : ℝ := 2 / (V ^ 4 * (1 + T / V ^ 2) ^ 3)

/-- L5b: W'' is the derivative of W'. -/
theorem hasDerivAt_W1 {V T : ℝ} (hV : V ≠ 0) (h : 1 + T / V ^ 2 ≠ 0) :
    HasDerivAt (fun T => W1 V T) (W2 V T) T := by
  have hf : HasDerivAt (fun T : ℝ => 1 + T / V ^ 2) (1 / V ^ 2) T :=
    ((hasDerivAt_id' T).div_const (V ^ 2)).const_add 1
  have hm := hf.mul hf
  have hd := (hasDerivAt_const T (-(1 / V ^ 2))).div hm (mul_ne_zero h h)
  have e : (fun T => W1 V T) = fun y => -(1 / V ^ 2) / ((1 + y / V ^ 2) * (1 + y / V ^ 2)) := by
    funext y; unfold W1; ring
  rw [e]
  refine hd.congr_deriv ?_
  unfold W2
  simp only [Pi.mul_apply]
  have hV2 : V ^ 2 ≠ 0 := pow_ne_zero 2 hV
  have h4 : V ^ 4 = V ^ 2 * V ^ 2 := by ring
  rw [h4]
  generalize 1 + T / V ^ 2 = u at h ⊢
  field_simp
  ring

/-- L5c: signs W' < 0 < W'' for tau >= 0. -/
theorem W1_neg {V T : ℝ} (hV : V ≠ 0) (hT : 0 ≤ T) : W1 V T < 0 := by
  unfold W1
  have hV2 : 0 < V ^ 2 := by positivity
  have hτ : 0 ≤ T / V ^ 2 := div_nonneg hT hV2.le
  have : 0 < (1 + T / V ^ 2) ^ 2 := by positivity
  have : 0 < 1 / V ^ 2 := by positivity
  apply div_neg_of_neg_of_pos <;> linarith [show 0 < (1 + T / V ^ 2) ^ 2 by positivity]

theorem W2_pos {V T : ℝ} (hV : V ≠ 0) (hT : 0 ≤ T) : 0 < W2 V T := by
  unfold W2
  have hV2 : 0 < V ^ 2 := by positivity
  have hτ : 0 ≤ T / V ^ 2 := div_nonneg hT hV2.le
  have h4 : 0 < V ^ 4 := by positivity
  have : 0 < (1 + T / V ^ 2) ^ 3 := by positivity
  positivity

/-- L5d: the second-variation identity W' + 2 f T W'' = (4 f tau/(1+tau) - 1)/(V^2 (1+tau)^2). -/
theorem second_variation {V T f : ℝ} (hV : V ≠ 0) (h : 1 + T / V ^ 2 ≠ 0) :
    W1 V T + 2 * f * T * W2 V T
      = (4 * f * (T / V ^ 2) / (1 + T / V ^ 2) - 1) / (V ^ 2 * (1 + T / V ^ 2) ^ 2) := by
  unfold W1 W2
  have hV2 : V ^ 2 ≠ 0 := pow_ne_zero 2 hV
  have hT : T = (T / V ^ 2) * V ^ 2 := by field_simp
  generalize hτ : T / V ^ 2 = τ at *
  subst hT
  have h4 : V ^ 4 = V ^ 2 * V ^ 2 := by ring
  rw [h4]
  field_simp
  ring

/-- L5e: at the TT projection f = 3/4 the k^4 coefficient is positive in L (destabilising) iff tau > 1/2. -/
theorem coeff_pos_of_gt {τ : ℝ} (h : 1 / 2 < τ) : 0 < 4 * (3 / 4) * τ / (1 + τ) - 1 := by
  have hp : 0 < 1 + τ := by linarith
  have e : 4 * (3 / 4) * τ / (1 + τ) - 1 = (2 * τ - 1) / (1 + τ) := by field_simp; ring
  rw [e]; exact div_pos (by linarith) hp

theorem coeff_neg_of_lt {τ : ℝ} (h0 : 0 ≤ τ) (h : τ < 1 / 2) : 4 * (3 / 4) * τ / (1 + τ) - 1 < 0 := by
  have hp : 0 < 1 + τ := by linarith
  have e : 4 * (3 / 4) * τ / (1 + τ) - 1 = (2 * τ - 1) / (1 + τ) := by field_simp; ring
  rw [e]; exact div_neg_of_neg_of_pos (by linarith) hp

/-- L5f: for any projection 0 <= f <= 1 the coefficient is negative (stable) when tau < 1/3. -/
theorem stable_below_third {τ f : ℝ} (h0 : 0 ≤ τ) (h : τ < 1 / 3) (_hf0 : 0 ≤ f) (hf1 : f ≤ 1) :
    4 * f * τ / (1 + τ) - 1 < 0 := by
  have hp : 0 < 1 + τ := by linarith
  have e : 4 * f * τ / (1 + τ) - 1 = (4 * f * τ - (1 + τ)) / (1 + τ) := by field_simp
  rw [e]
  apply div_neg_of_neg_of_pos _ hp
  nlinarith

/-- L5g: the projection of the point-mass tide diag(2,-1,-1) (n along x) on the TT polarisation
diag(1,0,-1) (wave vector along y): it is traceless and transverse, and f = 9/12 = 3/4. -/
def Rbar : Fin 3 → Fin 3 → ℝ := fun i j => if i = j then ![2, -1, -1] i else 0
def eplus : Fin 3 → Fin 3 → ℝ := fun i j => if i = j then ![1, 0, -1] i else 0

theorem eplus_traceless : (∑ i, eplus i i) = 0 := by
  simp [eplus, Fin.sum_univ_three]

theorem eplus_transverse_y : ∀ j, eplus 1 j = 0 := by
  intro j; fin_cases j <;> simp [eplus]

theorem projection_three_quarters :
    (∑ i, ∑ j, Rbar i j * eplus i j) ^ 2
      / ((∑ i, ∑ j, Rbar i j ^ 2) * (∑ i, ∑ j, eplus i j ^ 2)) = 3 / 4 := by
  simp [Rbar, eplus, Fin.sum_univ_three]
  norm_num

/-- L6: omega^2 = c^2 k^2 (1 - k^2/kc^2): the growth rate squared c^2 k^2 (k^2/kc^2 - 1) is unbounded in k. -/
theorem growth_unbounded {c kc : ℝ} (hc : 0 < c) (hk : 0 < kc) (M : ℝ) :
    ∃ k : ℝ, 0 < k ∧ M < c ^ 2 * k ^ 2 * (k ^ 2 / kc ^ 2 - 1) := by
  set A := c ^ 2 * kc ^ 2 with hA
  have hA0 : 0 < A := by positivity
  set N := max M 0 / A with hN
  have hN0 : 0 ≤ N := div_nonneg (le_max_right _ _) hA0.le
  refine ⟨kc * (N + 2), by positivity, ?_⟩
  have e : c ^ 2 * (kc * (N + 2)) ^ 2 * ((kc * (N + 2)) ^ 2 / kc ^ 2 - 1)
      = A * ((N + 2) ^ 2 * ((N + 2) ^ 2 - 1)) := by
    rw [hA]; field_simp
    try ring
  rw [e]
  have hAN : A * N = max M 0 := by rw [hN]; field_simp [hA0.ne']
  have h1 : N + 2 ≤ (N + 2) ^ 2 := by nlinarith
  have h2 : (3 : ℝ) ≤ (N + 2) ^ 2 - 1 := by nlinarith
  have h3 : (N + 2) * 3 ≤ (N + 2) ^ 2 * ((N + 2) ^ 2 - 1) :=
    mul_le_mul h1 h2 (by norm_num) (by positivity)
  have hbig : N < (N + 2) ^ 2 * ((N + 2) ^ 2 - 1) := by linarith
  have : A * N < A * ((N + 2) ^ 2 * ((N + 2) ^ 2 - 1)) := mul_lt_mul_of_pos_left hbig hA0
  linarith [le_max_left M 0]

end V4K2

#print axioms V4K2.Tinv_nonneg
#print axioms V4K2.Wt_pos
#print axioms V4K2.Wt_le_one
#print axioms V4K2.Wt_antitone
#print axioms V4K2.Wt_ge
#print axioms V4K2.pointmass_sum
#print axioms V4K2.tau_pointmass
#print axioms V4K2.mond_regime_bound
#print axioms V4K2.hasDerivAt_W
#print axioms V4K2.hasDerivAt_W1
#print axioms V4K2.W1_neg
#print axioms V4K2.W2_pos
#print axioms V4K2.second_variation
#print axioms V4K2.coeff_pos_of_gt
#print axioms V4K2.coeff_neg_of_lt
#print axioms V4K2.stable_below_third
#print axioms V4K2.eplus_traceless
#print axioms V4K2.eplus_transverse_y
#print axioms V4K2.projection_three_quarters
#print axioms V4K2.growth_unbounded
