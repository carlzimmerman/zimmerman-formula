/-
SSG1 algebra certificate. Lane: does a galaxy of individually screened stars sum to the a0 law?
Folder closure_2026_11_30/SSG1_screened_star_superposition. Written 2026-11-30 with the lane.
It certifies only algebraic steps the lane uses; not the physics, no number of the lane, and no label.
  response_q0: the screened response m/(1 - m + q^2 m/2) at q = 0 is the law's m/(1 - m).
  screened_le_law: at every wavenumber the screened response is at most the law's (0 < m < 1, q^2 >= 0).
  yukawa_total: a cloud (2/L^2) e^{-r/lam}/(4 pi r) with lam^2 = L^2 nu/(2 mu) carries (2/L^2) lam^2 = nu/mu.
  lam_perp, lam_par: lam^2 = m/(2(1 - m)) is 1/(2x) for m = 1/(1+x) and 1/(2x(x+2)) for m = 1/(1+x)^2.
  Y_second_difference: Y(x) = x/(1+x): Y(x+e) + Y(x-e) - 2Y(x) = -2e^2/((1+x)((1+x)^2 - e^2)).
  Y_concave_pair: for 0 < e < x the pair average is strictly below Y(x) (fluctuations along the field remove phantom).
  Y_transverse_le: x/(1 + sqrt(x^2 + e^2)) <= x/(1 + x) (fluctuations across the field remove phantom).
  law_fixed_point: with g = x^2/(1+x) (the smooth law in a uniform patch), (g + sqrt(g^2 + 4g))/2 = x, so R = 1.
  variance_scaling: at fixed rho, n m^2 with n = rho/M, m = k M is rho k^2 M (the second-order shift is linear in M).
  bubble_fraction_sq: (rho/M)^2 c^2 (k M)^3 = rho^2 c^2 k^3 M (bubble fraction^2 linear in the star's mass).
  bubble_monotone: n (4/3) pi r^3 <= n (4/3) pi R^3 for 0 <= r <= R, n >= 0.
  lone_recovery_product: r_rec = L^2/(2 r_M) gives r_rec r_M = L^2/2.
  lone_recovery_scaling: with r_i^2 = k M_i, (r_rec,1 / r_rec,2)^2 = M_2/M_1.
  hedgehog_bound: a star's hedgehog y (1+x)^2 / x is below a tolerance t when y < t x/(1+x)^2.
kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Adopts nothing.
MUTATE twin: every one of the 15 statements is falsified (sign, factor or exponent changed); this file must FAIL to compile,
with an error inside each theorem.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem response_q0 (m : ℝ) : m / (1 - m + 0 * m / 2) = m / (1 + m) := by ring_nf

theorem screened_le_law (m q2 : ℝ) (hm0 : 0 < m) (hm1 : m < 1) (hq : 0 ≤ q2) :
    m / (1 - m) ≤ m / (1 - m + q2 * m / 2) := by
  have h1 : 0 < 1 - m := by linarith
  have h2 : 0 ≤ q2 * m / 2 := by positivity
  apply div_le_div_of_nonneg_left (le_of_lt hm0) h1
  linarith

theorem yukawa_total (L nu mu : ℝ) (hL : 0 < L) (hmu : 0 < mu) :
    (2 / L^2) * (L^2 * nu / (2 * mu)) = 2 * nu / mu := by
  have : L ≠ 0 := ne_of_gt hL
  have : mu ≠ 0 := ne_of_gt hmu
  field_simp

theorem lam_perp (x : ℝ) (hx : 0 < x) :
    (1 / (1 + x)) / (2 * (1 - 1 / (1 + x))) = 1 / x := by
  have h1 : (1 + x) ≠ 0 := by linarith
  have h2 : x ≠ 0 := ne_of_gt hx
  have h3 : 1 - 1 / (1 + x) = x / (1 + x) := by field_simp; ring
  rw [h3]
  field_simp

theorem lam_par (x : ℝ) (hx : 0 < x) :
    (1 / (1 + x)^2) / (2 * (1 - 1 / (1 + x)^2)) = 1 / (2 * x * (x + 1)) := by
  have h1 : (1 + x) ≠ 0 := by linarith
  have h2 : x ≠ 0 := ne_of_gt hx
  have h3 : x + 2 ≠ 0 := by linarith
  have h4 : (1 + x)^2 - 1 ≠ 0 := by nlinarith
  field_simp
  ring

theorem Y_second_difference (x e : ℝ) (hx : 0 ≤ x) (he : 0 ≤ e) (hex : e < 1 + x) :
    (x + e) / (1 + x + e) + (x - e) / (1 + x - e) - 2 * (x / (1 + x))
      = 2 * e^2 / ((1 + x) * ((1 + x)^2 - e^2)) := by
  have h1 : 1 + x + e ≠ 0 := by linarith
  have h2 : 1 + x - e ≠ 0 := by linarith
  have h3 : 1 + x ≠ 0 := by linarith
  have h4 : (1 + x)^2 - e^2 ≠ 0 := by nlinarith
  field_simp
  ring

theorem Y_concave_pair (x e : ℝ) (he : 0 < e) (hex : e < x) :
    2 * (x / (1 + x)) < (x + e) / (1 + x + e) + (x - e) / (1 + x - e) := by
  have hx : 0 ≤ x := by linarith
  have key := Y_second_difference x e hx (le_of_lt he) (by linarith)
  have hden : 0 < (1 + x) * ((1 + x)^2 - e^2) := by
    have : 0 < (1 + x)^2 - e^2 := by nlinarith
    positivity
  have hneg : -2 * e^2 / ((1 + x) * ((1 + x)^2 - e^2)) < 0 := by
    apply div_neg_of_neg_of_pos _ hden
    nlinarith
  linarith

theorem Y_transverse_le (x e : ℝ) (hx : 0 ≤ x) :
    x / (1 + x) ≤ x / (1 + Real.sqrt (x^2 + e^2)) := by
  have hs : x ≤ Real.sqrt (x^2 + e^2) := by
    rw [show x = Real.sqrt (x^2) from (Real.sqrt_sq hx).symm]
    apply Real.sqrt_le_sqrt
    rw [Real.sq_sqrt (by positivity)]
    nlinarith [sq_nonneg e]
  apply div_le_div_of_nonneg_left hx (by linarith)
  linarith

theorem law_fixed_point (x : ℝ) (hx : 0 ≤ x) :
    (x^2 / (1 + x) + Real.sqrt ((x^2 / (1 + x))^2 + 4 * (x^2 / (1 + x)))) / 2 = x + 1 := by
  have h1 : (1 + x) ≠ 0 := by linarith
  have hpos : 0 < 1 + x := by linarith
  have hsq : (x^2 / (1 + x))^2 + 4 * (x^2 / (1 + x)) = (x * (x + 2) / (1 + x))^2 := by
    field_simp
    ring
  rw [hsq, Real.sqrt_sq (by positivity)]
  field_simp
  ring

theorem variance_scaling (rho k M : ℝ) (hM : M ≠ 0) : (rho / M) * (k * M)^2 = rho * k^2 * M^2 := by
  field_simp

theorem bubble_fraction_sq (rho c k M : ℝ) (hM : M ≠ 0) :
    (rho / M)^2 * c^2 * (k * M)^3 = rho^2 * c^2 * k^3 * M^2 := by
  field_simp

theorem bubble_monotone (n r R : ℝ) (hn : 0 ≤ n) (hr : 0 ≤ r) (hrR : r ≤ R) :
    n * (4 / 3) * Real.pi * R^3 ≤ n * (4 / 3) * Real.pi * r^3 := by
  have h3 : r^3 ≤ R^3 := by
    have := pow_le_pow_left₀ hr hrR 3
    simpa using this
  have hc : 0 ≤ n * (4 / 3) * Real.pi := by positivity
  nlinarith

theorem lone_recovery_product (L rM : ℝ) (hr : 0 < rM) : L^2 / (2 * rM) * rM = L^2 := by
  have : rM ≠ 0 := ne_of_gt hr
  field_simp

theorem lone_recovery_scaling (L k M1 M2 r1 r2 : ℝ) (hL : 0 < L) (hk : 0 < k) (h1 : 0 < M1) (h2 : 0 < M2)
    (hr1 : 0 < r1) (hr2 : 0 < r2) (e1 : r1^2 = k * M1) (e2 : r2^2 = k * M2) :
    ((L^2 / (2 * r1)) / (L^2 / (2 * r2)))^2 = M1 / M2 := by
  have : r1 ≠ 0 := ne_of_gt hr1
  have : r2 ≠ 0 := ne_of_gt hr2
  have : L ≠ 0 := ne_of_gt hL
  have : M1 ≠ 0 := ne_of_gt h1
  have : k ≠ 0 := ne_of_gt hk
  have hq : ((L^2 / (2 * r1)) / (L^2 / (2 * r2)))^2 = r2^2 / r1^2 := by
    field_simp
  rw [hq, e1, e2]
  field_simp

theorem hedgehog_bound (y x t : ℝ) (hx : 0 < x) (hy : y < t * x / (1 + x)^2) :
    t < y * (1 + x)^2 / x := by
  have h1 : 0 < (1 + x)^2 := by positivity
  rw [div_lt_iff₀ hx]
  rw [lt_div_iff₀ h1] at hy
  linarith
