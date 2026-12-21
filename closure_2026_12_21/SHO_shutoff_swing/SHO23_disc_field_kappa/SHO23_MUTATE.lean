/-
TWIN: every *_M theorem below is an altered copy and must fail; the originals stay so that each copy fails on its own.
SHO23: exact statements behind the disc-field measurement of kappa. Information only; kappa = 1/2 is FITTED.
Premise (physical, entered as definitions): the adopted static law mu(x) = x/(1+x), its inverse nu(s), and the flux mu(|g|/a) g.
Not certified here: that the numerical solver solves the equation, and the measured a0.
-/
import Mathlib

namespace SHO23

/-- the adopted law (premise) -/
noncomputable def mu (x : ℝ) : ℝ := x / (1 + x)
/-- its inverse as a boost of the Newtonian pull, s = g_N/a0 -/
noncomputable def nu (s : ℝ) : ℝ := (1 + Real.sqrt (1 + 4 / s)) / 2
/-- length of a field vector with components in the plane and across it -/
noncomputable def len (p q : ℝ) : ℝ := Real.sqrt (p ^ 2 + q ^ 2)
/-- first component of the flux whose divergence the static equation sets to 4 pi G rho -/
noncomputable def flux (a p q : ℝ) : ℝ := mu (len p q / a) * p

theorem len_scale (l p q : ℝ) (hl : 0 < l) : len (l * p) (l * q) = l * len p q := by
  unfold len
  rw [show (l * p) ^ 2 + (l * q) ^ 2 = l ^ 2 * (p ^ 2 + q ^ 2) by ring, Real.sqrt_mul (by positivity), Real.sqrt_sq hl.le]

/-- Masses and a0 multiplied by one factor multiply the field by it: the flux is homogeneous. -/
theorem flux_scale (l a p q : ℝ) (hl : 0 < l) : flux (l * a) (l * p) (l * q) = l * flux a p q := by
  unfold flux
  rw [len_scale l p q hl, mul_div_mul_left _ _ hl.ne']; ring

/-- The disc correction g/(nu(g_N/a) g_N) is unchanged by that factor. -/
theorem correction_scale (l a g n : ℝ) (hl : 0 < l) :
    (l * g) / (nu ((l * n) / (l * a)) * (l * n)) = g / (nu (n / a) * n) := by
  rw [mul_div_mul_left _ _ hl.ne', show nu (n / a) * (l * n) = l * (nu (n / a) * n) by ring, mul_div_mul_left _ _ hl.ne']

theorem nu_pos (s : ℝ) : 0 < nu s := by unfold nu; positivity

/-- nu inverts mu: with x = nu(s) s one has mu(x) nu(s) = 1. -/
theorem nu_inverts (s : ℝ) (hs : 0 < s) : mu (nu s * s) * nu s = 1 := by
  have hq : Real.sqrt (1 + 4 / s) ^ 2 = 1 + 4 / s := Real.sq_sqrt (by positivity)
  have h : s * nu s ^ 2 = 1 + nu s * s := by
    have h2 : s * Real.sqrt (1 + 4 / s) ^ 2 = s + 4 := by rw [hq]; field_simp
    unfold nu; nlinarith [h2]
  have hp : 0 < 1 + nu s * s := by have := nu_pos s; positivity
  unfold mu; rw [div_mul_eq_mul_div, div_eq_one_iff_eq hp.ne']; linarith [h]

/-- The field nu(|g_N|/a) g_N carries exactly the Newtonian flux. For a Kuzmin disc it is also curl-free (pen and paper: |g_N| depends
only on the distance from the image point), so it is the solution. -/
theorem flux_newton (a p q : ℝ) (ha : 0 < a) (h : 0 < len p q) :
    flux a (nu (len p q / a) * p) (nu (len p q / a) * q) = p := by
  unfold flux
  rw [len_scale _ p q (nu_pos _), mul_div_assoc, ← mul_assoc, nu_inverts _ (div_pos h ha), one_mul]

/-- Kuzmin disc, in the plane: the two Newtonian components m R/D^3 and m b/D^3 have length m/D^2, D^2 = R^2 + b^2. -/
theorem kuzmin_len (m R b D : ℝ) (hm : 0 < m) (hD : 0 < D) (h : D ^ 2 = R ^ 2 + b ^ 2) :
    len (m * R / D ^ 3) (m * b / D ^ 3) = m / D ^ 2 := by
  unfold len
  rw [show (m * R / D ^ 3) ^ 2 + (m * b / D ^ 3) ^ 2 = (m / D ^ 2) ^ 2 by
    rw [show (m * R / D ^ 3) ^ 2 + (m * b / D ^ 3) ^ 2 = m ^ 2 * (R ^ 2 + b ^ 2) / D ^ 6 by ring, ← h]; field_simp]
  exact Real.sqrt_sq (by positivity)

/-- nu falls with depth, so taking the in-plane component alone (the round relation) overstates the pull whenever a vertical component is present. -/
theorem round_overstates (a p q : ℝ) (ha : 0 < a) (hp : 0 < p) (hq : q ≠ 0) : nu (len p q / a) * p < nu (p / a) * p := by
  have hl : p < len p q := by
    unfold len; exact Real.lt_sqrt_of_sq_lt (by have := sq_pos_of_ne_zero hq; linarith)
  have h1 : 0 < p / a := div_pos hp ha
  have h2 : p / a < len p q / a := by gcongr
  apply mul_lt_mul_of_pos_right _ hp
  unfold nu
  have : 4 / (len p q / a) < 4 / (p / a) := by gcongr
  have := Real.sqrt_lt_sqrt (by have := h1.trans h2; positivity) (show 1 + 4 / (len p q / a) < 1 + 4 / (p / a) by linarith)
  linarith


theorem len_scale_M (l p q : ℝ) (hl : 0 < l) : len (l * p) (l * q) = l ^ 2 * len p q := by
  unfold len
  rw [show (l * p) ^ 2 + (l * q) ^ 2 = l ^ 2 * (p ^ 2 + q ^ 2) by ring, Real.sqrt_mul (by positivity), Real.sqrt_sq hl.le]

theorem flux_scale_M (l a p q : ℝ) (hl : 0 < l) : flux a (l * p) (l * q) = l * flux a p q := by
  unfold flux
  rw [len_scale l p q hl, mul_div_mul_left _ _ hl.ne']; ring

theorem correction_scale_M (l a g n : ℝ) (hl : 0 < l) :
    (l * g) / (nu ((l * n) / a) * (l * n)) = g / (nu (n / a) * n) := by
  rw [mul_div_mul_left _ _ hl.ne', show nu (n / a) * (l * n) = l * (nu (n / a) * n) by ring, mul_div_mul_left _ _ hl.ne']

theorem nu_pos_M (s : ℝ) : nu s < 0 := by unfold nu; positivity

theorem nu_inverts_M (s : ℝ) (hs : 0 < s) : mu (nu s * s) * nu s = 2 := by
  have hq : Real.sqrt (1 + 4 / s) ^ 2 = 1 + 4 / s := Real.sq_sqrt (by positivity)
  have h : s * nu s ^ 2 = 1 + nu s * s := by
    have h2 : s * Real.sqrt (1 + 4 / s) ^ 2 = s + 4 := by rw [hq]; field_simp
    unfold nu; nlinarith [h2]
  have hp : 0 < 1 + nu s * s := by have := nu_pos s; positivity
  unfold mu; rw [div_mul_eq_mul_div, div_eq_one_iff_eq hp.ne']; linarith [h]

theorem flux_newton_M (a p q : ℝ) (ha : 0 < a) (h : 0 < len p q) :
    flux a (nu (len p q / a) * p) (nu (len p q / a) * q) = q := by
  unfold flux
  rw [len_scale _ p q (nu_pos _), mul_div_assoc, ← mul_assoc, nu_inverts _ (div_pos h ha), one_mul]

theorem kuzmin_len_M (m R b D : ℝ) (hm : 0 < m) (hD : 0 < D) (h : D ^ 2 = R ^ 2 + b ^ 2) :
    len (m * R / D ^ 3) (m * b / D ^ 3) = m / D ^ 3 := by
  unfold len
  rw [show (m * R / D ^ 3) ^ 2 + (m * b / D ^ 3) ^ 2 = (m / D ^ 2) ^ 2 by
    rw [show (m * R / D ^ 3) ^ 2 + (m * b / D ^ 3) ^ 2 = m ^ 2 * (R ^ 2 + b ^ 2) / D ^ 6 by ring, ← h]; field_simp]
  exact Real.sqrt_sq (by positivity)

theorem round_overstates_M (a p q : ℝ) (ha : 0 < a) (hp : 0 < p) (hq : q ≠ 0) : nu (p / a) * p < nu (len p q / a) * p := by
  have hl : p < len p q := by
    unfold len; exact Real.lt_sqrt_of_sq_lt (by have := sq_pos_of_ne_zero hq; linarith)
  have h1 : 0 < p / a := div_pos hp ha
  have h2 : p / a < len p q / a := by gcongr
  apply mul_lt_mul_of_pos_right _ hp
  unfold nu
  have : 4 / (len p q / a) < 4 / (p / a) := by gcongr
  have := Real.sqrt_lt_sqrt (by have := h1.trans h2; positivity) (show 1 + 4 / (len p q / a) < 1 + 4 / (p / a) by linarith)
  linarith

end SHO23
