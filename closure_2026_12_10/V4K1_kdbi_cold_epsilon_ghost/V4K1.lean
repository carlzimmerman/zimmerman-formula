import DBI1

/-!
# V4K1 — the v4-KDBI proposal's cold sector, UV-ghost claim and eps regulator

Lane V4K1 (closure_2026_12_10/V4K1_kdbi_cold_epsilon_ghost/FROZEN_CRITERIA.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.
The cold component is cold dark energy.

Item 1 (L1, L2): the proposal's P_DBI(q) = rho_* c^2 q_max (1 - sqrt(1 - x^2)), x = q/q_max, has cold density
rho_* x/sqrt(1-x^2) = rho_* w, adiabatic speed c^2 q_max x (1 - x^2), held static depth c^2 q_max (x_F - x_e).
With w = x/sqrt(1-x^2): s(w) = x and the speed is DBI1's cs2B2, so DBI1's `depth_bound_B2` applies verbatim.
eps can only slow the linear growth (L2).
Item 2 (G1-G5): the quadratic action's algebra (K = 4 pi G).
Item 3 (E1): mu_eps(x) = (eps + x)/(1 + x) lowers g below the law at every y.
-/

namespace V4K1

open DBI1

/-! ## L1: P_DBI is DBI1's B2 form -/

/-- w(x) = x / sqrt(1 - x^2): the proposal's cold density over rho_* -/
noncomputable def wOf (x : ℝ) : ℝ := x / Real.sqrt (1 - x ^ 2)

/-- 1 + w(x)^2 = 1/(1 - x^2) -/
theorem one_add_w_sq (x : ℝ) (hx : 0 < x) (hx1 : x < 1) :
    1 + wOf x ^ 2 = 1 / (1 - x ^ 2) := by
  have hp : 0 < 1 - x ^ 2 := by nlinarith
  have hs : Real.sqrt (1 - x ^ 2) ^ 2 = 1 - x ^ 2 := Real.sq_sqrt hp.le
  have hs0 : 0 < Real.sqrt (1 - x ^ 2) := Real.sqrt_pos.mpr hp
  unfold wOf
  rw [div_pow, hs]
  field_simp
  ring

/-- sqrt(1 + w^2) = 1 / sqrt(1 - x^2) -/
theorem sqrt_one_add_w_sq (x : ℝ) (hx : 0 < x) (hx1 : x < 1) :
    Real.sqrt (1 + wOf x ^ 2) = 1 / Real.sqrt (1 - x ^ 2) := by
  have hp : 0 < 1 - x ^ 2 := by nlinarith
  have hs0 : 0 < Real.sqrt (1 - x ^ 2) := Real.sqrt_pos.mpr hp
  rw [one_add_w_sq x hx hx1, Real.sqrt_div' 1 hp.le, Real.sqrt_one]

/-- s(w(x)) = x : the proposal's x is DBI1's s -/
theorem s_wOf (x : ℝ) (hx : 0 < x) (hx1 : x < 1) : s (wOf x) = x := by
  have hp : 0 < 1 - x ^ 2 := by nlinarith
  have hs0 : 0 < Real.sqrt (1 - x ^ 2) := Real.sqrt_pos.mpr hp
  unfold s
  rw [sqrt_one_add_w_sq x hx hx1]
  unfold wOf
  field_simp

/-- the proposal's adiabatic speed P'/P'' (times c^2) equals DBI1's cs2B2 at q = q_max -/
theorem cs2_pdbi_eq (c2 qm x : ℝ) (hx : 0 < x) (hx1 : x < 1) :
    c2 * qm * x * (1 - x ^ 2) = cs2B2 c2 qm (wOf x) := by
  have hp : 0 < 1 - x ^ 2 := by nlinarith
  have hs0 : 0 < Real.sqrt (1 - x ^ 2) := Real.sqrt_pos.mpr hp
  have hs : Real.sqrt (1 - x ^ 2) ^ 2 = 1 - x ^ 2 := Real.sq_sqrt hp.le
  unfold cs2B2
  rw [sqrt_one_add_w_sq x hx hx1]
  unfold wOf
  have h3 : Real.sqrt (1 - x ^ 2) ^ 3 = (1 - x ^ 2) * Real.sqrt (1 - x ^ 2) := by
    rw [pow_succ, hs]
  field_simp
  rw [hs]

/-- the proposal's held static depth equals DBI1's depthB2 -/
theorem depth_pdbi_eq (c2 qm xe xF : ℝ) (hxe : 0 < xe) (hxe1 : xe < 1) (hxF : 0 < xF) (hxF1 : xF < 1) :
    c2 * qm * (xF - xe) = depthB2 c2 qm (wOf xe) (wOf xF) := by
  unfold depthB2
  rw [s_wOf xF hxF hxF1, s_wOf xe hxe hxe1]

/-- L1: DBI1's depth bound holds for P_DBI(q) for every q_max, rho_* and every R > 1:
if the forest cap holds at the forest density w_F = R w_e, the held depth before w_F is < c_F^2 (R^2 - 1)/2.
eps and W(T) do not enter the held static depth (grad Phi = grad Q, rho_P from P_DBI alone). -/
theorem pdbi_depth_bound (c2 cF2 qm xe xF R : ℝ) (hc2 : 0 < c2) (hq : 0 < qm)
    (hxe : 0 < xe) (hxe1 : xe < 1) (hxF : 0 < xF) (hxF1 : xF < 1) (hR : 1 < R)
    (hFw : wOf xF = R * wOf xe)
    (hcap : c2 * qm * xF * (1 - xF ^ 2) ≤ cF2) :
    c2 * qm * (xF - xe) < cF2 * ((R ^ 2 - 1) / 2) := by
  have hwe : 0 < wOf xe := by
    unfold wOf
    have hp : 0 < 1 - xe ^ 2 := by nlinarith
    exact div_pos hxe (Real.sqrt_pos.mpr hp)
  rw [depth_pdbi_eq c2 qm xe xF hxe hxe1 hxF hxF1, hFw]
  rw [cs2_pdbi_eq c2 qm xF hxF hxF1, hFw] at hcap
  exact depth_bound_B2 c2 cF2 qm (wOf xe) R hc2 hq hwe hR hcap

/-! ## L2: eps can only slow the linear growth -/

/-- L2: (m - eps u)/(m + (1 - eps) u) <= m/(m + u) for m > 0, u >= 0, 0 <= eps < 1 -/
theorem eps_slows_growth (m u eps : ℝ) (hm : 0 < m) (hu : 0 ≤ u) (he : 0 ≤ eps) (he1 : eps < 1) :
    (m - eps * u) / (m + (1 - eps) * u) ≤ m / (m + u) := by
  have hD1 : 0 < m + (1 - eps) * u := by nlinarith
  have hD2 : 0 < m + u := by linarith
  rw [div_le_div_iff₀ hD1 hD2]
  nlinarith [mul_nonneg he (mul_nonneg hu hu)]

/-! ## G1-G5: the quadratic action's algebra -/

/-- G1: integrating out Phi. With a = mu^2 - eps k^2 (Phi's net coefficient) and B = (1 - eps) k^2 + mu^2,
the reduced xi_t coefficient B - B^2/a equals the claim's k^2 B/(eps k^2 - mu^2). -/
theorem reduced_coeff (k2 mu2 eps : ℝ) (ha : mu2 - eps * k2 ≠ 0) :
    ((1 - eps) * k2 + mu2) - ((1 - eps) * k2 + mu2) ^ 2 / (mu2 - eps * k2)
      = k2 * ((1 - eps) * k2 + mu2) / (eps * k2 - mu2) := by
  have hb : eps * k2 - mu2 ≠ 0 := by
    intro h; apply ha; linarith
  field_simp
  ring

/-- G2a: for 0 < eps < 1 the reduced coefficient is negative for k^2 < mu^2/eps (k > 0) -/
theorem reduced_neg_eps (k2 mu2 eps : ℝ) (hk : 0 < k2) (hmu : 0 < mu2) (_he : 0 < eps) (he1 : eps < 1)
    (hJ : eps * k2 < mu2) :
    k2 * ((1 - eps) * k2 + mu2) / (eps * k2 - mu2) < 0 := by
  apply div_neg_of_pos_of_neg
  · have : 0 < (1 - eps) * k2 + mu2 := by nlinarith
    positivity
  · linarith

/-- G2b: at eps = 0 the reduced coefficient is negative at every k > 0 -/
theorem reduced_neg_eps0 (k2 mu2 : ℝ) (hk : 0 < k2) (hmu : 0 < mu2) :
    k2 * ((1 - 0) * k2 + mu2) / (0 * k2 - mu2) < 0 := by
  apply div_neg_of_pos_of_neg
  · positivity
  · linarith

/-- G3: the time-derivative coefficient before Phi is eliminated, B = (1 - eps) k^2 + mu^2, is > 0 -/
theorem kinetic_pos (k2 mu2 eps : ℝ) (hk : 0 ≤ k2) (hmu : 0 < mu2) (he1 : eps < 1) :
    0 < (1 - eps) * k2 + mu2 := by
  nlinarith

/-- G4a: an ordinary self-gravitating barotropic fluid (no AQUAL term: B = mu^2, a = mu^2 - k^2) has reduced
coefficient B - B^2/a = mu^2 k^2/(k^2 - mu^2), negative in the Jeans band k < mu. -/
theorem fluid_reduced (k2 mu2 : ℝ) (ha : mu2 - k2 ≠ 0) :
    mu2 - mu2 ^ 2 / (mu2 - k2) = mu2 * k2 / (k2 - mu2) := by
  have hb : k2 - mu2 ≠ 0 := by intro h; apply ha; linarith
  field_simp
  ring

theorem fluid_reduced_neg (k2 mu2 : ℝ) (_hk : 0 < k2) (hJ : k2 < mu2) :
    mu2 * k2 / (k2 - mu2) < 0 := by
  apply div_neg_of_pos_of_neg
  · have : 0 < mu2 := by linarith
    positivity
  · linarith

/-- G4b: pressureless dust (c_s -> 0, mu^2 -> infinity): the fluid's reduced coefficient tends to -k^2 < 0 at
every k. Stated exactly: mu^2 k^2/(k^2 - mu^2) + k^2 = k^4/(k^2 - mu^2), whose size is <= 2 k^4/mu^2 once
mu^2 >= 2 k^2 -/
theorem dust_limit (k2 mu2 : ℝ) (_hk : 0 ≤ k2) (hmu : 2 * k2 ≤ mu2) (hpos : 0 < mu2) :
    |mu2 * k2 / (k2 - mu2) + k2| ≤ 2 * k2 ^ 2 / mu2 := by
  have hd : k2 - mu2 < 0 := by linarith
  have hne : k2 - mu2 ≠ 0 := ne_of_lt hd
  have e : mu2 * k2 / (k2 - mu2) + k2 = k2 ^ 2 / (k2 - mu2) := by
    field_simp; ring
  rw [e, abs_div, abs_of_nonneg (sq_nonneg k2), abs_of_neg hd]
  rw [div_le_div_iff₀ (by linarith) hpos]
  nlinarith [sq_nonneg k2]

/-- G5: at eps = 0 the growth rate squared K rho0 mu^2/(k^2 + mu^2) is bounded by K rho0 (no UV catastrophe) -/
theorem rate_bounded (Krho k2 mu2 : ℝ) (hK : 0 ≤ Krho) (hk : 0 ≤ k2) (hmu : 0 < mu2) :
    Krho * mu2 / (k2 + mu2) ≤ Krho := by
  have hD : 0 < k2 + mu2 := by linarith
  rw [div_le_iff₀ hD]
  nlinarith [mul_nonneg hK hk]

/-! ## E1: the eps regulator lowers g at every y (spherical AQUAL, mu_eps(x) x = y) -/

/-- E1: if x (eps + x) = y (1 + x) and xL^2 = y (1 + xL) with x, xL, y > 0, eps > 0, then x < xL -/
theorem eps_lowers_g (x xL y eps : ℝ) (hx : 0 < x) (hxL : 0 < xL) (hy : 0 < y) (he : 0 < eps)
    (hE : x * (eps + x) = y * (1 + x)) (hL : xL ^ 2 = y * (1 + xL)) : x < xL := by
  by_contra h
  push Not at h
  -- x >= xL: then x^2 - y x - y >= xL^2 - y xL - y = 0 (the quadratic increases for t >= y/2 ... argue directly)
  have h1 : x ^ 2 - y * x - y = - eps * x := by nlinarith
  have h2 : (x - xL) * (x + xL - y) = - eps * x := by nlinarith
  -- xL > y (from xL^2 = y + y xL > y xL), so x + xL - y > 0
  have hxLy : y < xL := by nlinarith
  have hpos : 0 ≤ (x - xL) * (x + xL - y) := mul_nonneg (by linarith) (by linarith)
  nlinarith

/-- E1b: x <= y (1 + x)/eps, i.e. g <= g_N (1 + g/a0)/eps : 500 x Newton at most when g << a0 -/
theorem eps_newton_cap (x y eps : ℝ) (hx : 0 < x) (he : 0 < eps)
    (hE : x * (eps + x) = y * (1 + x)) : x ≤ y * (1 + x) / eps := by
  rw [le_div_iff₀ he]
  nlinarith

end V4K1

#print axioms V4K1.one_add_w_sq
#print axioms V4K1.sqrt_one_add_w_sq
#print axioms V4K1.s_wOf
#print axioms V4K1.cs2_pdbi_eq
#print axioms V4K1.depth_pdbi_eq
#print axioms V4K1.pdbi_depth_bound
#print axioms V4K1.eps_slows_growth
#print axioms V4K1.reduced_coeff
#print axioms V4K1.reduced_neg_eps
#print axioms V4K1.reduced_neg_eps0
#print axioms V4K1.kinetic_pos
#print axioms V4K1.fluid_reduced
#print axioms V4K1.fluid_reduced_neg
#print axioms V4K1.dust_limit
#print axioms V4K1.rate_bounded
#print axioms V4K1.eps_lowers_g
#print axioms V4K1.eps_newton_cap
