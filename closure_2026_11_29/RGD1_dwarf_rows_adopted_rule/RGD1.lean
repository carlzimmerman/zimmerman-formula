/-
RGD1: Lean statements for the algebra of lane RGD1_dwarf_rows_adopted_rule (closure_2026_11_29/RGD1_dwarf_rows_adopted_rule:
rgd1_rb2.py, rgd1_grade.py, FROZEN_CRITERIA.md) and of the read-only code it executes (RB2's law gl, Plummer field and
K_dsph as copied into rgd1_rb2.py; XJ1's surf_kpc; those folders are not touched). They certify the algebra, not the
physics, and no number or label of the lane. Fields in units of a0, radii in Plummer radii where the code uses them.
TEST lane; adopts nothing.

  law_solves          : gl(g_N) = g_N/2 + sqrt(g_N^2/4 + g_N) solves the law g^2 = g_N (1 + g) (a0 = 1), i.e.
                        g^2 / (a0 + g) = g_N.
  law_nu_form         : gl = nu(g_N) g_N with nu(y) = 1/2 + sqrt(1/4 + 1/y) (g_N > 0), gl's docstring form.
  law_ge_newton       : gl(g_N) >= g_N, so the law's cold dark energy mass m_law = (gl - g_N) r^2 / y is >= 0 (y > 0).
  field_from_mass     : g_N + y m_law / r^2 = gl with m_law = (gl - g_N) r^2 / y: inside R_3 the B6 field equals RB2's
                        law, and the cut field g_N + y m(r_J) / r^2 is continuous at r_J.
  b6_junction         : t = max(0, (X - min(m_law(R_3), X)) / (X - C_R(x_3))) is >= 0; the outside piece equals
                        m_law(R_3) at R_3; when m_law(R_3) <= X and C_R(x_3) < X it reaches X where C_R = X (turnaround).
  b6_over_share       : when m_law(R_3) >= X, t = 0 (no cold mass is added beyond R_3).
  q_inside            : Q = (1 + M3) / (1 + min(Mph, X)) is 1 where M3 equals the law (inside the host's R_3), and the
                        host mass V_c^2 d Q / G is then RB2's V_c^2 d / G.
  host_deep           : the host M_b = V_c^4 / (G a0) makes the law's deep field sqrt(a0 G M / r^2) equal V_c^2 / r.
  k_dsph              : k G M(<d) / d^3 (a / a0) with M = V_c^2 d Q / G equals RB2's K_dsph = k V_c^2 / d^2 (a / a0)
                        times Q (the Jacobi line K_dsph(...) * Qh).
  kweak_log_deriv     : for M(d) = c d Q(d), dlnM/dlnd = 1 + d Q' / Q, so the weak edge's 3 - dlnM/dlnd is
                        2 - dlnQ/dlnd (criteria section 2, item 2).
  central_diff_power  : kweak's central difference (ln Q(d e^e) - ln Q(d e^-e)) / (2 e) returns p exactly for
                        Q = A d^p; p = 0 (Q constant) gives k = 2 exactly.
  potential_force     : Phi = V_c^2 [ln r + I(r)] with I' = (Q - 1) / r has Phi' = V_c^2 Q / r = G M(<r) / r^2 for
                        M = V_c^2 r Q / G (the MW orbit potential).
  circular_radius     : L = r v_c with v_c = V_c sqrt(Q) iff r sqrt(Q) = L / V_c (the bisection's target).
  jacobi_point_mass   : r_J = d (m / (3 M_h))^(1/3) solves m / r_J^3 = 3 M_h / d^3 (ka5's point-mass check).
  r3_extrapolation    : R_3 = R0 10^((l - l0)/3) below the mass floor cubes to R0^3 10^(l - l0) (R_3 as M_b^(1/3)), and a
                        shift of delta dex in M_b moves it by the factor 10^(delta/3).
  plummer_r12         : FW_N = 2 (4/3)^3 / (1 + (4/3)^2)^(3/2) = 128/125 (the Plummer constant at R12 = 4/3).

kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
-/
import Mathlib

namespace RGD1

theorem law_solves (gN : ℝ) (hg : 0 ≤ gN) :
    (gN / 2 + Real.sqrt (gN ^ 2 / 4 + gN)) ^ 2 = gN * (1 + (gN / 2 + Real.sqrt (gN ^ 2 / 4 + gN))) := by
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ gN ^ 2 / 4 + gN by positivity)
  linear_combination hs

theorem law_nu_form (gN : ℝ) (hg : 0 < gN) :
    gN * (1 / 2 + Real.sqrt (1 / 4 + 1 / gN)) = gN / 2 + Real.sqrt (gN ^ 2 / 4 + gN) := by
  have e : gN ^ 2 / 4 + gN = gN ^ 2 * (1 / 4 + 1 / gN) := by
    field_simp
  rw [e, Real.sqrt_mul (sq_nonneg gN), Real.sqrt_sq hg.le]
  ring

theorem law_ge_newton (gN r y : ℝ) (hg : 0 ≤ gN) (hy : 0 < y) :
    gN ≤ gN / 2 + Real.sqrt (gN ^ 2 / 4 + gN) ∧
      0 ≤ ((gN / 2 + Real.sqrt (gN ^ 2 / 4 + gN)) - gN) * r ^ 2 / y := by
  have h := Real.sqrt_le_sqrt (show (gN / 2) ^ 2 ≤ gN ^ 2 / 4 + gN by nlinarith)
  rw [Real.sqrt_sq (by linarith)] at h
  constructor
  · linarith
  · exact div_nonneg (mul_nonneg (by linarith) (sq_nonneg r)) hy.le

theorem field_from_mass (gN gl r y : ℝ) (hr : r ≠ 0) (hy : y ≠ 0) :
    gN + y * ((gl - gN) * r ^ 2 / y) / r ^ 2 = gl := by
  have : y * ((gl - gN) * r ^ 2 / y) / r ^ 2 = gl - gN := by
    field_simp
  linarith

theorem b6_junction (X ml3 CR3 CRta : ℝ) (hml : ml3 ≤ X) (hCR : CR3 < X) (hta : CRta = X) :
    0 ≤ max 0 ((X - min ml3 X) / (X - CR3)) ∧
      ml3 + max 0 ((X - min ml3 X) / (X - CR3)) * (CR3 - CR3) = ml3 ∧
      ml3 + max 0 ((X - min ml3 X) / (X - CR3)) * (CRta - CR3) = X := by
  refine ⟨le_max_left _ _, by ring, ?_⟩
  rw [min_eq_left hml, max_eq_right (div_nonneg (by linarith) (by linarith)), hta,
    div_mul_cancel₀ _ (sub_pos.mpr hCR).ne']
  ring

theorem b6_over_share (X ml3 CR3 : ℝ) (h : X ≤ ml3) : max 0 ((X - min ml3 X) / (X - CR3)) = 0 := by
  rw [min_eq_right h, sub_self, zero_div, max_self]

theorem q_inside (M3 law V d G : ℝ) (hl : 0 ≤ law) (h : M3 = law) :
    (1 + M3) / (1 + law) = 1 ∧ V ^ 2 * d * ((1 + M3) / (1 + law)) / G = V ^ 2 * d / G := by
  have e : (1 + M3) / (1 + law) = 1 := by rw [h]; exact div_self (by linarith)
  exact ⟨e, by rw [e, mul_one]⟩

theorem host_deep (V G a0 r M : ℝ) (hV : 0 < V) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r)
    (hM : M = V ^ 4 / (G * a0)) : Real.sqrt (a0 * (G * M / r ^ 2)) = V ^ 2 / r := by
  have e : a0 * (G * M / r ^ 2) = (V ^ 2 / r) ^ 2 := by
    rw [hM]; field_simp
  rw [e, Real.sqrt_sq (by positivity)]

theorem k_dsph (k G V d a a0 q : ℝ) (hG : G ≠ 0) (hd : d ≠ 0) (ha : a0 ≠ 0) :
    k * G * (V ^ 2 * d * q / G) / d ^ 3 * a / a0 = k * V ^ 2 / d ^ 2 * a / a0 * q := by
  field_simp

theorem kweak_log_deriv (Q : ℝ → ℝ) (q' c d : ℝ) (hQ : HasDerivAt Q q' d) (hQd : 0 < Q d) (hd : 0 < d)
    (hc : 0 < c) :
    HasDerivAt (fun x => Real.log (c * x * Q x)) (1 / d + q' / Q d) d ∧
      3 - d * (1 / d + q' / Q d) = 2 - d * q' / Q d := by
  have h1 : HasDerivAt (fun x => c * x * Q x) (c * 1 * Q d + c * d * q') d :=
    ((hasDerivAt_id d).const_mul c).mul hQ
  have hne : c * d * Q d ≠ 0 := by positivity
  have h2 := h1.log hne
  refine ⟨h2.congr_deriv ?_, ?_⟩
  · field_simp
  · field_simp
    ring

theorem central_diff_power (A p d e : ℝ) (hA : 0 < A) (hd : 0 < d) (he : e ≠ 0) :
    (Real.log (A * (d * Real.exp e) ^ p) - Real.log (A * (d * Real.exp (-e)) ^ p)) / (2 * e) = p := by
  have h1 : 0 < d * Real.exp e := by positivity
  have h2 : 0 < d * Real.exp (-e) := by positivity
  rw [Real.log_mul hA.ne' (by positivity), Real.log_mul hA.ne' (by positivity),
    Real.log_rpow h1, Real.log_rpow h2, Real.log_mul hd.ne' (by positivity),
    Real.log_mul hd.ne' (by positivity), Real.log_exp, Real.log_exp]
  rw [div_eq_iff (mul_ne_zero two_ne_zero he)]
  ring

theorem potential_force (I : ℝ → ℝ) (V G q r : ℝ) (hr : 0 < r) (hG : G ≠ 0)
    (hI : HasDerivAt I ((q - 1) / r) r) :
    HasDerivAt (fun s => V ^ 2 * (Real.log s + I s)) (V ^ 2 * q / r) r ∧
      V ^ 2 * q / r = G * (V ^ 2 * r * q / G) / r ^ 2 := by
  have h := ((Real.hasDerivAt_log hr.ne').add hI).const_mul (V ^ 2)
  refine ⟨h.congr_deriv ?_, ?_⟩
  · field_simp
    ring
  · field_simp

theorem circular_radius (r V q L : ℝ) (hV : 0 < V) :
    r * (V * Real.sqrt q) = L ↔ r * Real.sqrt q = L / V := by
  rw [eq_div_iff hV.ne', show r * (V * Real.sqrt q) = r * Real.sqrt q * V by ring]

theorem jacobi_point_mass (m Mh d : ℝ) (hm : 0 < m) (hM : 0 < Mh) (hd : 0 < d) :
    m / (d * (m / (3 * Mh)) ^ ((1 : ℝ) / 3)) ^ 3 = 3 * Mh / d ^ 3 := by
  have hc : ((m / (3 * Mh)) ^ ((1 : ℝ) / 3)) ^ 3 = m / (3 * Mh) := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]
    norm_num
  rw [mul_pow, hc]
  field_simp

theorem r3_extrapolation (R0 l l0 δ : ℝ) (hR : 0 < R0) :
    (R0 * (10 : ℝ) ^ ((l - l0) / 3)) ^ 3 = R0 ^ 3 * (10 : ℝ) ^ (l - l0) ∧
      R0 * (10 : ℝ) ^ ((l + δ - l0) / 3) / (R0 * (10 : ℝ) ^ ((l - l0) / 3)) = (10 : ℝ) ^ (δ / 3) := by
  constructor
  · rw [mul_pow, ← Real.rpow_natCast ((10 : ℝ) ^ ((l - l0) / 3)), ← Real.rpow_mul (by norm_num)]
    congr 2
    push_cast
    ring
  · rw [mul_div_mul_left _ _ hR.ne', ← Real.rpow_sub (by norm_num)]
    congr 1
    ring

theorem plummer_r12 :
    2 * (4 / 3 : ℝ) ^ 3 / (1 + (4 / 3 : ℝ) ^ 2) ^ ((3 : ℝ) / 2) = 128 / 125 := by
  have : (1 + (4 / 3 : ℝ) ^ 2) ^ ((3 : ℝ) / 2) = 125 / 27 := by
    rw [show (1 + (4 / 3 : ℝ) ^ 2) = (5 / 3) ^ (2 : ℝ) by norm_num, ← Real.rpow_mul (by norm_num)]
    norm_num
  rw [this]; norm_num

end RGD1

-- kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
