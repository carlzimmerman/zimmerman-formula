import Mathlib

/-!
# PNX1.Stress — the clock's cold-dust term K(Q) and its stress (lane PNX1, regime S-fall)

Form B's action (A) (FINAL_THEORY_2026_11_07.md:17-25; QX17 RESULT.md:21) carries the cold-dust term
L_K = mu_K^2 (Q - 1)^2 / (2K). PNX1's sympy (`pnx1_derive.py`, D1) varies sqrt(-g) L_K on a general metric:
T^Q_mn = g_mn L_K + Q L_K'(Q) n_m n_n (QX17 E4). Proved here:
* `LK_hasDeriv`: L_K'(Q) = mu_K^2 (Q - 1)/K.
* `TQ_zero_at_one`: both pieces of T^Q vanish at Q = 1, so in regime S-fall (free clock, Q = 1) the action's non-GR
  stress is identically zero and the metric equation is Einstein's.
* `rhoQ_formula`: the energy density the foliation sees, n.n T = -L_K + Q L_K' = (mu_K^2/2K)(Q^2 - 1) (QX17 K5).
-/

namespace PNX1

/-- the cold-dust Lagrangian density of action (A) -/
noncomputable def LK (mu2 K Q : ℝ) : ℝ := mu2 * (Q - 1) ^ 2 / (2 * K)

/-- its Q-derivative -/
noncomputable def LKp (mu2 K Q : ℝ) : ℝ := mu2 * (Q - 1) / K

theorem LK_hasDeriv (mu2 K Q : ℝ) (hK : K ≠ 0) : HasDerivAt (fun q => LK mu2 K q) (LKp mu2 K Q) Q := by
  unfold LK LKp
  have h1 : HasDerivAt (fun q : ℝ => q - 1) 1 Q := (hasDerivAt_id' Q).sub_const 1
  have h3 := ((h1.mul h1).const_mul mu2).div_const (2 * K)
  have e : (fun q : ℝ => mu2 * (q - 1) ^ 2 / (2 * K)) = fun q => mu2 * ((q - 1) * (q - 1)) / (2 * K) := by
    funext q; ring
  rw [e]
  exact h3.congr_deriv (by field_simp; ring)

/-- the two scalar coefficients of T^Q_mn = g_mn L_K + Q L_K' n_m n_n -/
noncomputable def TQg (mu2 K Q : ℝ) : ℝ := LK mu2 K Q
noncomputable def TQn (mu2 K Q : ℝ) : ℝ := Q * LKp mu2 K Q

theorem TQ_zero_at_one (mu2 K : ℝ) : TQg mu2 K 1 = 0 ∧ TQn mu2 K 1 = 0 := by
  unfold TQg TQn LK LKp; constructor <;> simp

/-- n^m n^n T^Q_mn with n.n = -1 -/
theorem rhoQ_formula (mu2 K Q : ℝ) (hK : K ≠ 0) :
    -TQg mu2 K Q + TQn mu2 K Q = mu2 / (2 * K) * (Q ^ 2 - 1) := by
  unfold TQg TQn LK LKp; field_simp; ring

/-- the S-fall khronon equation of L_K alone, nabla_m [n^m L_K'(Q)] = 0, is solved by Q = 1:
    the charge L_K'(1) = 0 -/
theorem charge_zero_at_one (mu2 K : ℝ) : LKp mu2 K 1 = 0 := by unfold LKp; simp

end PNX1
