import Mathlib
/-!
H2N1 (criteria frozen d10bb6a4cc): G8b (H2) step 2, the Pi^6 blend's non-radial test, algebraic core.

The frozen-coefficient principal symbol of form B's PN quadratic action (V3X's L2 with the stiffness gamma_L Theta,
Theta = f''(q)), for H = diag(h1, h2, h3) in its own frame and a general direction xi = (x1, x2, x3):
  P-constraint symbol    S_P = H + G xi xi^T,           G = gamma_L Theta
  Xi-constraint symbol   xi.S_P^-1.xi = qH / (1 + G qH), qH = x1^2/h1 + x2^2/h2 + x3^2/h3
  wave root              Omega^2 = rho (k^2 / chi - K),  chi = qH / (1 + G qH) + mu^2 / K
  principal coefficient  c^2 = rho G K / (K + G mu^2)
(route (i), h2n1_symbol.py, sympy residual 0). The background inequalities are hypotheses:
  I1 K > 0, I2/I3 G = gamma_L f''(q) > 0 where q > 0 (>= 0 everywhere), I4 h_i >= K, I5 rho > 0, I6 mu^2 >= 0.
Lean certifies the implication from them to positivity, under the stated hypotheses. It does NOT certify that the
inequalities hold on the backgrounds (numerical, h2n1_numeric.py) nor f'' >= 0 on pieces 2-4 of the blend (exact
Sturm counts in sympy). No `sorry`, no `axiom`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/

namespace H2N1

/-- qH = xi.H^-1.xi for H = diag(h1,h2,h3). -/
noncomputable def qH (h1 h2 h3 x1 x2 x3 : ℝ) : ℝ := x1 ^ 2 / h1 + x2 ^ 2 / h2 + x3 ^ 2 / h3

/-- k^2 = |xi|^2. -/
def k2 (x1 x2 x3 : ℝ) : ℝ := x1 ^ 2 + x2 ^ 2 + x3 ^ 2

/-- The wave root of L2 at mu = 0: rho (k^2 (1 + G qH) / qH - K). -/
noncomputable def root0 (K G rho q k : ℝ) : ℝ := rho * (k * (1 + G * q) / q - K)

/-- The principal coefficient: rho G K / (K + G mu^2). -/
noncomputable def c2 (K G rho nu : ℝ) : ℝ := rho * G * K / (K + G * nu)

/-- L1: the P-constraint symbol H + G xi xi^T is positive definite (G2, ellipticity of the dP constraint). -/
theorem L1_SP_posdef (K G h1 h2 h3 x1 x2 x3 v1 v2 v3 : ℝ) (hK : 0 < K) (hG : 0 ≤ G)
    (h1K : K ≤ h1) (h2K : K ≤ h2) (h3K : K ≤ h3) (hv : 0 < v1 ^ 2 + v2 ^ 2 + v3 ^ 2) :
    0 < h1 * v1 ^ 2 + h2 * v2 ^ 2 + h3 * v3 ^ 2 + G * (x1 * v1 + x2 * v2 + x3 * v3) ^ 2 := by
  have a1 : K * v1 ^ 2 ≤ h1 * v1 ^ 2 := mul_le_mul_of_nonneg_right h1K (sq_nonneg v1)
  have a2 : K * v2 ^ 2 ≤ h2 * v2 ^ 2 := mul_le_mul_of_nonneg_right h2K (sq_nonneg v2)
  have a3 : K * v3 ^ 2 ≤ h3 * v3 ^ 2 := mul_le_mul_of_nonneg_right h3K (sq_nonneg v3)
  have a4 : 0 ≤ G * (x1 * v1 + x2 * v2 + x3 * v3) ^ 2 := mul_nonneg hG (sq_nonneg _)
  have a5 : 0 < K * (v1 ^ 2 + v2 ^ 2 + v3 ^ 2) := mul_pos hK hv
  nlinarith

/-- qH > 0 for xi ≠ 0 and h_i > 0. -/
theorem qH_pos (h1 h2 h3 x1 x2 x3 : ℝ) (h1p : 0 < h1) (h2p : 0 < h2) (h3p : 0 < h3)
    (hx : 0 < k2 x1 x2 x3) : 0 < qH h1 h2 h3 x1 x2 x3 := by
  unfold qH; unfold k2 at hx
  rcases (show 0 < x1 ^ 2 ∨ 0 < x2 ^ 2 ∨ 0 < x3 ^ 2 by
      by_contra hc; push_neg at hc
      nlinarith [sq_nonneg x1, sq_nonneg x2, sq_nonneg x3]) with h | h | h
  · have : 0 < x1 ^ 2 / h1 := div_pos h h1p
    have : 0 ≤ x2 ^ 2 / h2 := div_nonneg (sq_nonneg _) h2p.le
    have : 0 ≤ x3 ^ 2 / h3 := div_nonneg (sq_nonneg _) h3p.le
    linarith
  · have : 0 ≤ x1 ^ 2 / h1 := div_nonneg (sq_nonneg _) h1p.le
    have : 0 < x2 ^ 2 / h2 := div_pos h h2p
    have : 0 ≤ x3 ^ 2 / h3 := div_nonneg (sq_nonneg _) h3p.le
    linarith
  · have : 0 ≤ x1 ^ 2 / h1 := div_nonneg (sq_nonneg _) h1p.le
    have : 0 ≤ x2 ^ 2 / h2 := div_nonneg (sq_nonneg _) h2p.le
    have : 0 < x3 ^ 2 / h3 := div_pos h h3p
    linarith

/-- L2: the Xi-constraint symbol xi.S_P^-1.xi = qH / (1 + G qH) is positive (G3). -/
theorem L2_sigmaXi_pos (G q : ℝ) (hG : 0 ≤ G) (hq : 0 < q) : 0 < q / (1 + G * q) := by
  have : 0 < 1 + G * q := by nlinarith [mul_nonneg hG hq.le]
  exact div_pos hq this

/-- Lemma: K qH ≤ k^2 when h_i ≥ K > 0 (k^2 - K qH = sum x_i^2 (1 - K/h_i)). -/
theorem K_qH_le_k2 (K h1 h2 h3 x1 x2 x3 : ℝ) (hK : 0 < K) (h1K : K ≤ h1) (h2K : K ≤ h2) (h3K : K ≤ h3) :
    K * qH h1 h2 h3 x1 x2 x3 ≤ k2 x1 x2 x3 := by
  unfold qH k2
  have h1p : 0 < h1 := lt_of_lt_of_le hK h1K
  have h2p : 0 < h2 := lt_of_lt_of_le hK h2K
  have h3p : 0 < h3 := lt_of_lt_of_le hK h3K
  have e1 : K * (x1 ^ 2 / h1) ≤ x1 ^ 2 := by
    rw [mul_div_assoc', div_le_iff₀ h1p]; nlinarith [sq_nonneg x1]
  have e2 : K * (x2 ^ 2 / h2) ≤ x2 ^ 2 := by
    rw [mul_div_assoc', div_le_iff₀ h2p]; nlinarith [sq_nonneg x2]
  have e3 : K * (x3 ^ 2 / h3) ≤ x3 ^ 2 := by
    rw [mul_div_assoc', div_le_iff₀ h3p]; nlinarith [sq_nonneg x3]
  nlinarith

/-- L3: the principal coefficient c^2 = rho G K / (K + G mu^2) is positive (G5, every direction; it carries no xi). -/
theorem L3_c2_pos (K G rho nu : ℝ) (hK : 0 < K) (hG : 0 < G) (hrho : 0 < rho) (hnu : 0 ≤ nu) :
    0 < c2 K G rho nu := by
  unfold c2
  have : 0 < K + G * nu := by nlinarith [mul_nonneg hG.le hnu]
  positivity

/-- L4 (core): at mu = 0 the full wave root is positive for every xi ≠ 0, given I1, I3 (G > 0), I4, I5. -/
theorem L4_root0_pos (K G rho q k : ℝ) (hK : 0 < K) (hG : 0 < G) (hrho : 0 < rho) (hq : 0 < q)
    (hk : 0 < k) (hKq : K * q ≤ k) : 0 < root0 K G rho q k := by
  unfold root0
  have e : k * (1 + G * q) / q - K = (k - K * q) / q + G * k := by
    field_simp; ring
  rw [e]
  have : 0 ≤ (k - K * q) / q := div_nonneg (by linarith) hq.le
  have : 0 < G * k := mul_pos hG hk
  positivity

/-- L4 on the symbol: for H = diag(h_i) with h_i ≥ K and any xi ≠ 0. -/
theorem L4_symbol (K G rho h1 h2 h3 x1 x2 x3 : ℝ) (hK : 0 < K) (hG : 0 < G) (hrho : 0 < rho)
    (h1K : K ≤ h1) (h2K : K ≤ h2) (h3K : K ≤ h3) (hx : 0 < k2 x1 x2 x3) :
    0 < root0 K G rho (qH h1 h2 h3 x1 x2 x3) (k2 x1 x2 x3) :=
  L4_root0_pos K G rho _ _ hK hG hrho
    (qH_pos h1 h2 h3 x1 x2 x3 (lt_of_lt_of_le hK h1K) (lt_of_lt_of_le hK h2K) (lt_of_lt_of_le hK h3K) hx) hx
    (K_qH_le_k2 K h1 h2 h3 x1 x2 x3 hK h1K h2K h3K)

/-- L4 at G = 0 (q ≤ 0, the degenerate set, raw = blend): the root is still ≥ 0 (no negative gradient energy). -/
theorem L4_root0_nonneg_G0 (K rho q k : ℝ) (hrho : 0 ≤ rho) (hq : 0 < q) (hKq : K * q ≤ k) :
    0 ≤ root0 K 0 rho q k := by
  unfold root0
  have e : k * (1 + 0 * q) / q - K = (k - K * q) / q := by field_simp; ring
  rw [e]
  exact mul_nonneg hrho (div_nonneg (by linarith) hq.le)

/-- L5: the blend's first piece f'' = A q^4 (A = 734183424/8922115) is positive for q ≠ 0. -/
theorem L5_first_piece (q : ℝ) (hq : q ≠ 0) : 0 < (734183424 / 8922115 : ℝ) * q ^ 4 := by
  have : 0 < q ^ 4 := by positivity
  positivity

/-! ## Counter-instances (the planted twins TW2 and TW3 read algebraically) -/

/-- TW2: a wrong-sign Pi^6 term (G < 0) gives a negative wave root at mu = 0: G = -1/2, rho = K = h = 1,
xi = (10, 0, 0), so qH = k^2 = 100. -/
theorem TW2_counter : root0 1 (-1 / 2) 1 100 100 < 0 := by
  unfold root0; norm_num

/-- TW2 (ellipticity): with G < 0 the P-constraint symbol loses definiteness: h + G |xi|^2 = 1 - 50 < 0 along xi. -/
theorem TW2_SP_counter : (1 : ℝ) * 10 ^ 2 + (-1 / 2) * (10 * 10) ^ 2 < 0 := by norm_num

/-- TW3: h1 = K/2 < K (a non-convex W) gives a negative root at mu = 0: G = 1/1000, rho = K = 1, xi = (1,0,0),
qH = 1/(1/2) = 2, k^2 = 1. -/
theorem TW3_counter : root0 1 (1 / 1000) 1 2 1 < 0 := by
  unfold root0; norm_num

/-! ## Exact-rational instances at the worst graded point found on each footing (route (ii), h2n1_point.json):
B4 (lone Sun) at s ~ 9.46e3 L*, q ~ 5.7e-4 / 3.8e-4; K = 1 units, values rounded DOWN (rho, G) and h rounded down to 1.
canonical: rho 1.9863e-11, G = gamma Theta 4.2428e-12, mu^2 = 21700^2; alt: rho 1.7151e-11, G 8.9156e-13, mu^2 = 22900^2.
The mu = 0 instance uses xi = (1/100, 0, 0) along the P direction, h = 1 (I4 at equality, the least favourable). -/

theorem inst_canonical_c2_P9 : 0 < c2 1 (42428 / 10 ^ 16) (19863 / 10 ^ 15) (21700 ^ 2) := by
  unfold c2; norm_num

theorem inst_alt_c2_P9 : 0 < c2 1 (89156 / 10 ^ 18) (17151 / 10 ^ 15) (22900 ^ 2) := by
  unfold c2; norm_num

theorem inst_canonical_root_mu0 : 0 < root0 1 (42428 / 10 ^ 16) (19863 / 10 ^ 15) (1 / 10000) (1 / 10000) := by
  unfold root0; norm_num

theorem inst_alt_root_mu0 : 0 < root0 1 (89156 / 10 ^ 18) (17151 / 10 ^ 15) (1 / 10000) (1 / 10000) := by
  unfold root0; norm_num

end H2N1
