/-
RSC1: Lean statements for the algebra of lane RSC1_rule_six_row_census (closure_2026_11_29/RSC1_rule_six_row_census:
rsc1_census.py, rsc1_posthoc.py, FROZEN_CRITERIA.md) and of the parts of XJ1's layout it executes read-only
(xj1_lens3.py's profile_E and SRH1's Mph; those folders are not touched). They certify the algebra, not the physics, and
no number or label of the lane. Radii x are in r_M = sqrt(G M_b / a0), masses in M_b. TEST lane; adopts nothing.

  mph_half_form       : Mph(x) = sqrt(1/4 + x^2) - 1/2 (the code's form) equals (sqrt(1 + 4 x^2) - 1) / 2.
  point_mass_law      : on a point mass, g_N = a0 / x^2 and g = a0 m / x^2 with m = (1 + sqrt(1 + 4 x^2)) / 2 solve
                        the law g^2 = g_N (a0 + g), i.e. g^2 / (a0 + g) = g_N; m is the total over the baryons.
  cold_mass_is_mph    : the cold dark energy mass m - 1 in units of M_b is Mph(x).
  mph_at_cap          : Mph(x_t) = X at x_t = sqrt(X (X + 1)) (profile_E's xt), and Mph(x) <= X for 0 <= x <= x_t, so
                        the law's capped halo min(Mph, X) is Mph there.
  junction_total_cont : with t = (X - C_in) / (X - C_R(R_3)), the outside piece C_in + t [C_R(r) - C_R(R_3)] equals
                        C_in at R_3 (continuity) and X at the turnaround radius where C_R = X.
  mratio_inside       : where the adopted layout equals the law (inside R_3), mratio = (1 + M3) / (1 + law) is 1 and its
                        log10 is 0.
  dex_line            : the class line in log10 mass: |log10 r| <= L iff 10^(-L) <= r <= 10^L (r > 0; L = 0.02).
  contain_ratio       : r / R_3 <= 1 iff r <= R_3 (R_3 > 0), the containment test of classes L and contain_class.
  weight_unit         : the projector's weight 1 - sqrt(max(1 - q^2, 0)) (the code's clip) lies in [0, 1] for every q.
  weight_antitone_r   : for 0 < R and 0 < r1 <= r2 the weight at q = R / r2 is at most the weight at q = R / r1: the
                        weight does not increase with r.
  projector_bounds    : the projector's sum c_0 + sum_i w_i (c_{i+1} - c_i) with c non-decreasing and w in [0, 1] lies
                        between c_0 = C(R) and c_n = C(r_max) (telescoping).
  sis_antideriv       : G(s) = s - sqrt(s^2 - u^2) + u arccos(u / s) has derivative 1 - sqrt(1 - u^2 / s^2) for
                        0 < u < s: the projector's weight integrated against dC = ds (the cut isothermal sphere).
  sis_known_answer    : C(u) + G(1) - G(u) with C(u) = min(u, 1) is u arccos u + 1 - sqrt(1 - u^2), KA3's closed form
                        (R_t = 1), for 0 < u < 1.
  rM_scaling          : r_M(k M) = sqrt(k) r_M(M): sqrt(G (k M) / a0) = sqrt(k) sqrt(G M / a0) for k >= 0.
  host_deep           : the host mass M = V_c^4 / (G a0) (dwarf_rows) makes the law's deep field sqrt(a0 G M / r^2)
                        equal V_c^2 / r, a flat curve at V_c.
  jacobi_dex          : with r_J^3 = m d^3 / (3 M_h), a host mass M_h 10^delta gives r_J 10^(-delta/3): a host-mass
                        change of delta dex moves the Jacobi radius by delta/3 dex (rsc1_posthoc.py).

kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
-/
import Mathlib

namespace RSC1

theorem mph_half_form (x : ℝ) : Real.sqrt (1 / 4 + x ^ 2) - 1 / 2 = (Real.sqrt (1 + 4 * x ^ 2) - 1) / 2 := by
  have h : Real.sqrt (1 + 4 * x ^ 2) = 2 * Real.sqrt (1 / 4 + x ^ 2) := by
    rw [show (1 : ℝ) + 4 * x ^ 2 = 2 ^ 2 * (1 / 4 + x ^ 2) by ring, Real.sqrt_mul (by norm_num),
      Real.sqrt_sq (by norm_num)]
  rw [h]; ring

theorem point_mass_law (a0 x : ℝ) (ha : 0 < a0) (hx : 0 < x) :
    (a0 * ((1 + Real.sqrt (1 + 4 * x ^ 2)) / 2) / x ^ 2) ^ 2 =
      (a0 / x ^ 2) * (a0 + a0 * ((1 + Real.sqrt (1 + 4 * x ^ 2)) / 2) / x ^ 2) := by
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ 1 + 4 * x ^ 2 by positivity)
  have hx2 : x ^ 2 ≠ 0 := by positivity
  field_simp
  nlinarith [hs]

theorem cold_mass_is_mph (x : ℝ) :
    (1 + Real.sqrt (1 + 4 * x ^ 2)) / 2 - 1 = Real.sqrt (1 / 4 + x ^ 2) - 1 / 2 := by
  have h : Real.sqrt (1 + 4 * x ^ 2) = 2 * Real.sqrt (1 / 4 + x ^ 2) := by
    rw [show (1 : ℝ) + 4 * x ^ 2 = 2 ^ 2 * (1 / 4 + x ^ 2) by ring, Real.sqrt_mul (by norm_num),
      Real.sqrt_sq (by norm_num)]
  rw [h]; ring

theorem mph_at_cap (X x : ℝ) (hX : 0 ≤ X) (hx : 0 ≤ x) (hxt : x ≤ Real.sqrt (X * (X + 1))) :
    Real.sqrt (1 / 4 + Real.sqrt (X * (X + 1)) ^ 2) - 1 / 2 = X ∧ Real.sqrt (1 / 4 + x ^ 2) - 1 / 2 ≤ X := by
  have hp : 0 ≤ X * (X + 1) := by positivity
  have e : 1 / 4 + Real.sqrt (X * (X + 1)) ^ 2 = (X + 1 / 2) ^ 2 := by rw [Real.sq_sqrt hp]; ring
  constructor
  · rw [e, Real.sqrt_sq (by linarith)]; ring
  · have h2 : x ^ 2 ≤ X * (X + 1) := by
      have := pow_le_pow_left₀ hx hxt 2
      rwa [Real.sq_sqrt hp] at this
    have : Real.sqrt (1 / 4 + x ^ 2) ≤ X + 1 / 2 := by
      rw [Real.sqrt_le_left (by linarith)]
      nlinarith
    linarith

theorem junction_total_cont (X Cin CRs CRta : ℝ) (h : X - CRs ≠ 0) (hta : CRta = X) :
    Cin + (X - Cin) / (X - CRs) * (CRs - CRs) = Cin ∧ Cin + (X - Cin) / (X - CRs) * (CRta - CRs) = X := by
  constructor
  · ring
  · rw [hta, div_mul_cancel₀ _ h]; ring

theorem mratio_inside (M3 law : ℝ) (hl : 0 ≤ law) (h : M3 = law) :
    (1 + M3) / (1 + law) = 1 ∧ Real.logb 10 ((1 + M3) / (1 + law)) = 0 := by
  have e : (1 + M3) / (1 + law) = 1 := by rw [h]; exact div_self (by linarith)
  exact ⟨e, by rw [e, Real.logb_one]⟩

theorem dex_line (r L : ℝ) (hr : 0 < r) :
    |Real.logb 10 r| ≤ L ↔ (10 : ℝ) ^ (-L) ≤ r ∧ r ≤ (10 : ℝ) ^ L := by
  rw [abs_le]
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨?_, ?_⟩
    · exact (Real.le_logb_iff_rpow_le (by norm_num) hr).mp (by linarith)
    · exact (Real.logb_le_iff_le_rpow (by norm_num) hr).mp h2
  · rintro ⟨h1, h2⟩
    refine ⟨?_, ?_⟩
    · have := (Real.le_logb_iff_rpow_le (by norm_num) hr).mpr h1; linarith
    · exact (Real.logb_le_iff_le_rpow (by norm_num) hr).mpr h2

theorem contain_ratio (r R3 : ℝ) (hR : 0 < R3) : r / R3 ≤ 1 ↔ r ≤ R3 := by
  exact div_le_one hR

theorem weight_unit (q : ℝ) :
    0 ≤ 1 - Real.sqrt (max (1 - q ^ 2) 0) ∧ 1 - Real.sqrt (max (1 - q ^ 2) 0) ≤ 1 := by
  have h1 : max (1 - q ^ 2) 0 ≤ 1 := max_le (by nlinarith [sq_nonneg q]) (by norm_num)
  have s1 := Real.sqrt_le_sqrt h1
  rw [Real.sqrt_one] at s1
  constructor <;> linarith [Real.sqrt_nonneg (max (1 - q ^ 2) 0)]

theorem weight_antitone_r (R r1 r2 : ℝ) (hR : 0 < R) (h1 : 0 < r1) (h12 : r1 ≤ r2) :
    1 - Real.sqrt (max (1 - (R / r2) ^ 2) 0) ≤ 1 - Real.sqrt (max (1 - (R / r1) ^ 2) 0) := by
  have hq : R / r2 ≤ R / r1 := div_le_div_of_nonneg_left hR.le h1 h12
  have hr2 : 0 < r2 := by linarith
  have hq0 : 0 ≤ R / r2 := by positivity
  have hsq : (R / r2) ^ 2 ≤ (R / r1) ^ 2 := pow_le_pow_left₀ hq0 hq 2
  have hm : max (1 - (R / r1) ^ 2) 0 ≤ max (1 - (R / r2) ^ 2) 0 := max_le_max (by linarith) le_rfl
  have := Real.sqrt_le_sqrt hm
  linarith

theorem projector_bounds (n : ℕ) (c w : ℕ → ℝ) (hc : ∀ i, c i ≤ c (i + 1)) (hw0 : ∀ i, 0 ≤ w i)
    (hw1 : ∀ i, w i ≤ 1) :
    c 0 ≤ c 0 + ∑ i ∈ Finset.range n, w i * (c (i + 1) - c i) ∧
      c 0 + ∑ i ∈ Finset.range n, w i * (c (i + 1) - c i) ≤ c n := by
  have tel : ∑ i ∈ Finset.range n, (c (i + 1) - c i) = c n - c 0 := Finset.sum_range_sub c n
  constructor
  · have : 0 ≤ ∑ i ∈ Finset.range n, w i * (c (i + 1) - c i) :=
      Finset.sum_nonneg (fun i _ => mul_nonneg (hw0 i) (by linarith [hc i]))
    linarith
  · have : ∑ i ∈ Finset.range n, w i * (c (i + 1) - c i) ≤ ∑ i ∈ Finset.range n, (c (i + 1) - c i) :=
      Finset.sum_le_sum (fun i _ => by
        have := mul_nonneg (sub_nonneg.mpr (hw1 i)) (sub_nonneg.mpr (hc i))
        nlinarith)
    linarith

theorem sis_antideriv (u r : ℝ) (hu : 0 < u) (hur : u < r) :
    HasDerivAt (fun s => s - Real.sqrt (s ^ 2 - u ^ 2) + u * Real.arccos (u / s))
      (1 - Real.sqrt (1 - u ^ 2 / r ^ 2)) r := by
  have hr : 0 < r := by linarith
  have hq : u / r < 1 := by rw [div_lt_one hr]; exact hur
  have hpos : 0 < r ^ 2 - u ^ 2 := by nlinarith
  have h1 : HasDerivAt (fun s => s ^ 2 - u ^ 2) (2 * r) r := by
    simpa using (hasDerivAt_pow 2 r).sub_const (u ^ 2)
  have h2 := h1.sqrt hpos.ne'
  have h3 : HasDerivAt (fun s => u / s) (u * -(r ^ 2)⁻¹) r := by
    have := (hasDerivAt_inv hr.ne').const_mul u
    simpa [div_eq_mul_inv] using this
  have h4 := (Real.hasDerivAt_arccos (by linarith [div_pos hu hr]) hq.ne).comp r h3
  have h5 := ((hasDerivAt_id r).sub h2).add (h4.const_mul u)
  have e1 : Real.sqrt (1 - (u / r) ^ 2) = Real.sqrt (r ^ 2 - u ^ 2) / r := by
    rw [show 1 - (u / r) ^ 2 = (r ^ 2 - u ^ 2) / r ^ 2 by field_simp, Real.sqrt_div' _ (by positivity),
      Real.sqrt_sq hr.le]
  have e2 : Real.sqrt (1 - u ^ 2 / r ^ 2) = Real.sqrt (r ^ 2 - u ^ 2) / r := by
    rw [← e1]; congr 1; ring
  have hs := Real.sq_sqrt hpos.le
  have hs0 : 0 < Real.sqrt (r ^ 2 - u ^ 2) := Real.sqrt_pos.mpr hpos
  have key : 1 - 2 * r / (2 * Real.sqrt (r ^ 2 - u ^ 2)) +
      u * (-(1 / Real.sqrt (1 - (u / r) ^ 2)) * (u * -(r ^ 2)⁻¹)) = 1 - Real.sqrt (1 - u ^ 2 / r ^ 2) := by
    rw [e1, e2]
    field_simp
    nlinarith [hs]
  exact h5.congr_deriv key

theorem sis_known_answer (u : ℝ) (hu : 0 < u) (hu1 : u < 1) :
    min u 1 + ((1 - Real.sqrt (1 ^ 2 - u ^ 2) + u * Real.arccos (u / 1)) -
      (u - Real.sqrt (u ^ 2 - u ^ 2) + u * Real.arccos (u / u))) =
      u * Real.arccos u + 1 - Real.sqrt (1 - u ^ 2) := by
  rw [min_eq_left hu1.le, div_one, div_self hu.ne', Real.arccos_one, sub_self, Real.sqrt_zero, one_pow]
  ring

theorem rM_scaling (G M a0 k : ℝ) (hk : 0 ≤ k) :
    Real.sqrt (G * (k * M) / a0) = Real.sqrt k * Real.sqrt (G * M / a0) := by
  rw [show G * (k * M) / a0 = k * (G * M / a0) by ring, Real.sqrt_mul hk]

theorem host_deep (V G a0 r M : ℝ) (hV : 0 < V) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r)
    (hM : M = V ^ 4 / (G * a0)) : Real.sqrt (a0 * (G * M / r ^ 2)) = V ^ 2 / r := by
  have e : a0 * (G * M / r ^ 2) = (V ^ 2 / r) ^ 2 := by
    rw [hM]; field_simp
  rw [e, Real.sqrt_sq (by positivity)]

theorem jacobi_dex (rJ rJ' m d Mh δ : ℝ) (hr : 0 < rJ) (hr' : 0 < rJ') (hm : 0 < m) (hd : 0 < d) (hM : 0 < Mh)
    (h1 : rJ ^ 3 = m * d ^ 3 / (3 * Mh)) (h2 : rJ' ^ 3 = m * d ^ 3 / (3 * (Mh * (10 : ℝ) ^ δ))) :
    rJ' = rJ * (10 : ℝ) ^ (-δ / 3) ∧ Real.logb 10 (rJ' / rJ) = -δ / 3 := by
  have hp : 0 < (10 : ℝ) ^ δ := by positivity
  have hc : ((10 : ℝ) ^ (-δ / 3)) ^ 3 = ((10 : ℝ) ^ δ)⁻¹ := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (by norm_num), ← Real.rpow_neg (by norm_num)]
    norm_num
  have he : rJ' = rJ * (10 : ℝ) ^ (-δ / 3) := by
    have hq : 0 < rJ * (10 : ℝ) ^ (-δ / 3) := by positivity
    have : rJ' ^ 3 = (rJ * (10 : ℝ) ^ (-δ / 3)) ^ 3 := by
      rw [mul_pow, hc, h1, h2]; field_simp
    exact (pow_left_inj₀ hr'.le hq.le (by norm_num)).mp this
  refine ⟨he, ?_⟩
  rw [he, mul_div_cancel_left₀ _ hr.ne', Real.logb_rpow (by norm_num) (by norm_num)]

end RSC1

-- kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
