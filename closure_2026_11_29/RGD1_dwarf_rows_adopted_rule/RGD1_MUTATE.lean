/-
RGD1 MUTATE twin: the statements of RGD1.lean, each with one false change (a sign, a factor, a constant or an
inequality direction) and the same proof script. Every theorem is false and must fail (expected: exit 1, an error
inside every theorem). TEST lane; adopts nothing. The change in each:

  law_solves_mut          : constant: g_N (2 + g) in place of g_N (1 + g).
  law_nu_form_mut         : factor: 2 / y in nu.
  law_ge_newton_mut       : factor: gl >= 2 g_N.
  field_from_mass_mut     : factor: 2 gl.
  b6_junction_mut         : factor: total 2 X at turnaround.
  b6_over_share_mut       : constant: t = 1.
  q_inside_mut            : factor: 2 V_c^2 d / G.
  host_deep_mut           : factor: V_c^2 / r^2.
  k_dsph_mut              : factor: d^3 in place of d^2.
  kweak_log_deriv_mut     : constant: 3 in place of 2.
  central_diff_power_mut  : factor: 2 p.
  potential_force_mut     : factor: V_c^2 Q / r^2 as Phi'.
  circular_radius_mut     : factor: L V_c in place of L / V_c.
  jacobi_point_mass_mut   : factor: d^2 in place of d^3.
  r3_extrapolation_mut    : constant: exponent delta/2.
  plummer_r12_mut         : constant: 64/125.

kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
-/
import Mathlib

namespace RGD1_MUTATE

theorem law_solves_mut (gN : ℝ) (hg : 0 ≤ gN) :
    (gN / 2 + Real.sqrt (gN ^ 2 / 4 + gN)) ^ 2 = gN * (2 + (gN / 2 + Real.sqrt (gN ^ 2 / 4 + gN))) := by
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ gN ^ 2 / 4 + gN by positivity)
  linear_combination hs

theorem law_nu_form_mut (gN : ℝ) (hg : 0 < gN) :
    gN * (1 / 2 + Real.sqrt (1 / 4 + 2 / gN)) = gN / 2 + Real.sqrt (gN ^ 2 / 4 + gN) := by
  have e : gN ^ 2 / 4 + gN = gN ^ 2 * (1 / 4 + 1 / gN) := by
    field_simp
  rw [e, Real.sqrt_mul (sq_nonneg gN), Real.sqrt_sq hg.le]
  ring

theorem law_ge_newton_mut (gN r y : ℝ) (hg : 0 ≤ gN) (hy : 0 < y) :
    2 * gN ≤ gN / 2 + Real.sqrt (gN ^ 2 / 4 + gN) ∧
      0 ≤ ((gN / 2 + Real.sqrt (gN ^ 2 / 4 + gN)) - gN) * r ^ 2 / y := by
  have h := Real.sqrt_le_sqrt (show (gN / 2) ^ 2 ≤ gN ^ 2 / 4 + gN by nlinarith)
  rw [Real.sqrt_sq (by linarith)] at h
  constructor
  · linarith
  · exact div_nonneg (mul_nonneg (by linarith) (sq_nonneg r)) hy.le

theorem field_from_mass_mut (gN gl r y : ℝ) (hr : r ≠ 0) (hy : y ≠ 0) :
    gN + y * ((gl - gN) * r ^ 2 / y) / r ^ 2 = 2 * gl := by
  have : y * ((gl - gN) * r ^ 2 / y) / r ^ 2 = gl - gN := by
    field_simp
  linarith

theorem b6_junction_mut (X ml3 CR3 CRta : ℝ) (hml : ml3 ≤ X) (hCR : CR3 < X) (hta : CRta = X) :
    0 ≤ max 0 ((X - min ml3 X) / (X - CR3)) ∧
      ml3 + max 0 ((X - min ml3 X) / (X - CR3)) * (CR3 - CR3) = ml3 ∧
      ml3 + max 0 ((X - min ml3 X) / (X - CR3)) * (CRta - CR3) = 2 * X := by
  refine ⟨le_max_left _ _, by ring, ?_⟩
  rw [min_eq_left hml, max_eq_right (div_nonneg (by linarith) (by linarith)), hta,
    div_mul_cancel₀ _ (sub_pos.mpr hCR).ne']
  ring

theorem b6_over_share_mut (X ml3 CR3 : ℝ) (h : X ≤ ml3) : max 0 ((X - min ml3 X) / (X - CR3)) = 1 := by
  rw [min_eq_right h, sub_self, zero_div, max_self]

theorem q_inside_mut (M3 law V d G : ℝ) (hl : 0 ≤ law) (h : M3 = law) :
    (1 + M3) / (1 + law) = 1 ∧ V ^ 2 * d * ((1 + M3) / (1 + law)) / G = 2 * V ^ 2 * d / G := by
  have e : (1 + M3) / (1 + law) = 1 := by rw [h]; exact div_self (by linarith)
  exact ⟨e, by rw [e, mul_one]⟩

theorem host_deep_mut (V G a0 r M : ℝ) (hV : 0 < V) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r)
    (hM : M = V ^ 4 / (G * a0)) : Real.sqrt (a0 * (G * M / r ^ 2)) = V ^ 2 / r ^ 2 := by
  have e : a0 * (G * M / r ^ 2) = (V ^ 2 / r) ^ 2 := by
    rw [hM]; field_simp
  rw [e, Real.sqrt_sq (by positivity)]

theorem k_dsph_mut (k G V d a a0 q : ℝ) (hG : G ≠ 0) (hd : d ≠ 0) (ha : a0 ≠ 0) :
    k * G * (V ^ 2 * d * q / G) / d ^ 3 * a / a0 = k * V ^ 2 / d ^ 3 * a / a0 * q := by
  field_simp

theorem kweak_log_deriv_mut (Q : ℝ → ℝ) (q' c d : ℝ) (hQ : HasDerivAt Q q' d) (hQd : 0 < Q d) (hd : 0 < d)
    (hc : 0 < c) :
    HasDerivAt (fun x => Real.log (c * x * Q x)) (1 / d + q' / Q d) d ∧
      3 - d * (1 / d + q' / Q d) = 3 - d * q' / Q d := by
  have h1 : HasDerivAt (fun x => c * x * Q x) (c * 1 * Q d + c * d * q') d :=
    ((hasDerivAt_id d).const_mul c).mul hQ
  have hne : c * d * Q d ≠ 0 := by positivity
  have h2 := h1.log hne
  refine ⟨h2.congr_deriv ?_, ?_⟩
  · field_simp
  · field_simp
    ring

theorem central_diff_power_mut (A p d e : ℝ) (hA : 0 < A) (hd : 0 < d) (he : e ≠ 0) :
    (Real.log (A * (d * Real.exp e) ^ p) - Real.log (A * (d * Real.exp (-e)) ^ p)) / (2 * e) = 2 * p := by
  have h1 : 0 < d * Real.exp e := by positivity
  have h2 : 0 < d * Real.exp (-e) := by positivity
  rw [Real.log_mul hA.ne' (by positivity), Real.log_mul hA.ne' (by positivity),
    Real.log_rpow h1, Real.log_rpow h2, Real.log_mul hd.ne' (by positivity),
    Real.log_mul hd.ne' (by positivity), Real.log_exp, Real.log_exp]
  rw [div_eq_iff (mul_ne_zero two_ne_zero he)]
  ring

theorem potential_force_mut (I : ℝ → ℝ) (V G q r : ℝ) (hr : 0 < r) (hG : G ≠ 0)
    (hI : HasDerivAt I ((q - 1) / r) r) :
    HasDerivAt (fun s => V ^ 2 * (Real.log s + I s)) (V ^ 2 * q / r ^ 2) r ∧
      V ^ 2 * q / r = G * (V ^ 2 * r * q / G) / r ^ 2 := by
  have h := ((Real.hasDerivAt_log hr.ne').add hI).const_mul (V ^ 2)
  refine ⟨h.congr_deriv ?_, ?_⟩
  · field_simp
    ring
  · field_simp

theorem circular_radius_mut (r V q L : ℝ) (hV : 0 < V) :
    r * (V * Real.sqrt q) = L ↔ r * Real.sqrt q = L * V := by
  rw [eq_div_iff hV.ne', show r * (V * Real.sqrt q) = r * Real.sqrt q * V by ring]

theorem jacobi_point_mass_mut (m Mh d : ℝ) (hm : 0 < m) (hM : 0 < Mh) (hd : 0 < d) :
    m / (d * (m / (3 * Mh)) ^ ((1 : ℝ) / 3)) ^ 3 = 3 * Mh / d ^ 2 := by
  have hc : ((m / (3 * Mh)) ^ ((1 : ℝ) / 3)) ^ 3 = m / (3 * Mh) := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]
    norm_num
  rw [mul_pow, hc]
  field_simp

theorem r3_extrapolation_mut (R0 l l0 δ : ℝ) (hR : 0 < R0) :
    (R0 * (10 : ℝ) ^ ((l - l0) / 3)) ^ 3 = R0 ^ 3 * (10 : ℝ) ^ (l - l0) ∧
      R0 * (10 : ℝ) ^ ((l + δ - l0) / 3) / (R0 * (10 : ℝ) ^ ((l - l0) / 3)) = (10 : ℝ) ^ (δ / 2) := by
  constructor
  · rw [mul_pow, ← Real.rpow_natCast ((10 : ℝ) ^ ((l - l0) / 3)), ← Real.rpow_mul (by norm_num)]
    congr 2
    push_cast
    ring
  · rw [mul_div_mul_left _ _ hR.ne', ← Real.rpow_sub (by norm_num)]
    congr 1
    ring

theorem plummer_r12_mut :
    2 * (4 / 3 : ℝ) ^ 3 / (1 + (4 / 3 : ℝ) ^ 2) ^ ((3 : ℝ) / 2) = 64 / 125 := by
  have : (1 + (4 / 3 : ℝ) ^ 2) ^ ((3 : ℝ) / 2) = 125 / 27 := by
    rw [show (1 + (4 / 3 : ℝ) ^ 2) = (5 / 3) ^ (2 : ℝ) by norm_num, ← Real.rpow_mul (by norm_num)]
    norm_num
  rw [this]; norm_num

end RGD1_MUTATE

-- kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
