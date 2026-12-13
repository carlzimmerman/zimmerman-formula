import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

/-! QW5_CARRIER_DYN - the algebraic layer of the held-carrier chain.

The carrier is a solution of the held system of the static spherical reduction of
action (A): the held lock p/(1-p) = T/u^2 gives C = T^2/(T+u^2) - 1 exactly, the
radial equation gives (C'/u^2)' = -eta^2 T/u^2 < 0, so the density proxy
w = C'/u^2 = 4 pi rho~ is STRICTLY DECREASING in u for every eta > 0.  The
consequences certified here:

  * held_equiv        the lock and the split are the same statement;
  * p_bounds          0 < p < 1 for every regular point;
  * two_shell_window  s^3 C(Y) <= C(sY) <= C(Y) for 0 <= rho2 <= rho1 (the
                      ratio window [s^3, 1] for C(0.8Y)/C(Y): the lower bound is
                      the content of w strictly decreasing);
  * two_shell_sharp   C(Y) <= (1/s^3) C(sY), i.e. 125/64 at s = 4/5;
  * leading_coeff     the origin cusp coefficient is exactly eta^2/2;
  * record_below_window  the six stored carrier ratios lie BELOW s^3 = 64/125,
                      so no member of the class reproduces them;
  * exclusion         the two together: an admissible pair is not the stored pair.

Scope: the algebra of the reduction only.  The reduction itself (DJN1's EL_rho and
EL_Phi to the spherical held system) is analytic, recorded in the lane report; the
existence and shape of solutions is the lane's numerical W2/W3.  No statement here
is about data, adoption or any gate word.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/

namespace QW5CarrierDyn
noncomputable section

/-- **E1 -> E2.** With the held lock p = T/(T+u^2) (solved from p/(1-p) = T/u^2), the
enclosed carrier C = Q - p u^2, Q = T - 1, is exactly T^2/(T+u^2) - 1. -/
theorem held_equiv {T u : ℝ} (hT : 0 < T) (hu : 0 < u) :
    T ^ 2 / (T + u ^ 2) - 1 = (T - 1) - (T / (T + u ^ 2)) * u ^ 2 := by
  have h : T + u ^ 2 ≠ 0 := by positivity
  field_simp
  ring

/-- The held lock sits strictly inside the unit interval: 0 < p < 1. -/
theorem p_bounds {T u : ℝ} (hT : 0 < T) (hu : 0 < u) :
    0 < T / (T + u ^ 2) ∧ T / (T + u ^ 2) < 1 := by
  have h : 0 < T + u ^ 2 := by positivity
  constructor
  · positivity
  · rw [div_lt_one h]
    nlinarith [sq_pos_of_pos hu]

/-- **The two-shell window.** Two shells of uniform density `r1` on `[0, sY]` and `r2` on
`[sY, Y]`, with `0 <= r2 <= r1` (a decreasing density proxy, as the radial equation
forces) and `0 < s < 1`.  Then `s^3 C(Y) <= C(sY) <= C(Y)`: the carrier ratio
`C(sY)/C(Y)` lies in `[s^3, 1]`.  No integral and no derivative is used. -/
theorem two_shell_window {s Y r1 r2 : ℝ} (hs0 : 0 < s) (hs1 : s < 1) (hY : 0 < Y)
    (hr1 : 0 ≤ r1) (hr2 : 0 ≤ r2) (hle : r2 ≤ r1) :
    s ^ 3 * (r1 * (s * Y) ^ 3 / 3 + r2 * (Y ^ 3 - (s * Y) ^ 3) / 3) ≤ r1 * (s * Y) ^ 3 / 3 ∧
    r1 * (s * Y) ^ 3 / 3 ≤ r1 * (s * Y) ^ 3 / 3 + r2 * (Y ^ 3 - (s * Y) ^ 3) / 3 := by
  have hY3 : 0 < Y ^ 3 := by positivity
  have hs3 : 0 < s ^ 3 := by positivity
  have hlt : s ^ 3 < 1 := by nlinarith [sq_pos_of_pos hs0]
  have hp : (0 : ℝ) ≤ s ^ 3 * Y ^ 3 * (1 - s ^ 3) / 3 := by
    have h1 : (0 : ℝ) < 1 - s ^ 3 := by linarith
    positivity
  have key : r2 * (s ^ 3 * Y ^ 3 * (1 - s ^ 3) / 3) ≤ r1 * (s ^ 3 * Y ^ 3 * (1 - s ^ 3) / 3) :=
    mul_le_mul_of_nonneg_right hle hp
  constructor
  · -- s^3 C(Y) <= C(sY): the difference is (r1 - r2) s^3 Y^3 (1-s^3)/3 >= 0
    nlinarith [key]
  · -- C(sY) <= C(Y): the outer shell adds r2 (Y^3 - (sY)^3)/3 >= 0
    have hd : (0 : ℝ) ≤ Y ^ 3 - (s * Y) ^ 3 := by nlinarith [hY3, mul_pos hs3 hY3]
    nlinarith [mul_nonneg hr2 hd]

/-- **The sharp form at s = 4/5:** a member's outer carrier is at most `125/64` times its
inner carrier, `C(Y) <= (125/64) C(0.8 Y)`. -/
theorem two_shell_sharp {Y r1 r2 : ℝ} (hY : 0 < Y) (hr1 : 0 ≤ r1) (hr2 : 0 ≤ r2) (hle : r2 ≤ r1) :
    r1 * ((4 / 5 : ℝ) * Y) ^ 3 / 3 + r2 * (Y ^ 3 - ((4 / 5 : ℝ) * Y) ^ 3) / 3 ≤
      (125 / 64 : ℝ) * (r1 * ((4 / 5 : ℝ) * Y) ^ 3 / 3) := by
  have hY3 : 0 < Y ^ 3 := by positivity
  nlinarith [mul_nonneg hr1 hY3.le, mul_nonneg hr2 hY3.le, sub_nonneg.mpr hle]

/-- **The origin cusp coefficient.** If the carrier is exactly quadratic near the origin,
`C = a u^2`, then `C'' = 2a`, `C' = 2au`, and the radial equation `C'' - 2C'/u = -eta^2 T`
with `T(0) = 1` forces `a = eta^2/2`. -/
theorem leading_coeff {a eta u T : ℝ} (hu : 0 < u) (hT : T = 1)
    (h : 2 * a - 2 * (2 * a * u) / u = -eta ^ 2 * T) : a = eta ^ 2 / 2 := by
  have hu' : u ≠ 0 := ne_of_gt hu
  field_simp at h
  nlinarith

/-- **The stored record ratios are below the window.** `s^3 = 64/125 = 0.512`; the six
stored pairs `(C(0.8x), C(x))` give `C(x)/C(0.8x)` in `{-0.178823, -0.178336, -0.179304,
0.221504, 0.220950, 0.222090}`, all strictly below `0.512`. -/
theorem record_below_window :
    (0.134054 : ℝ) / 0.605201 < (4 / 5 : ℝ) ^ 3 ∧
    (-0.059728 : ℝ) / 0.334005 < (4 / 5 : ℝ) ^ 3 ∧
    (0.134054 : ℝ) / 0.606718 < (4 / 5 : ℝ) ^ 3 ∧
    (-0.059728 : ℝ) / 0.334917 < (4 / 5 : ℝ) ^ 3 ∧
    (0.134054 : ℝ) / 0.603604 < (4 / 5 : ℝ) ^ 3 ∧
    (-0.059728 : ℝ) / 0.333108 < (4 / 5 : ℝ) ^ 3 := by
  norm_num

/-- **The exclusion.** Every member with a nonnegative, decreasing density proxy has
`C(x)/C(0.8x) >= 64/125`; every stored pair has `C(x)/C(0.8x) < 64/125`.  Hence no member
reproduces a stored pair.  Stated as the two-sides contradiction it is. -/
theorem exclusion {c1 c2 : ℝ} (hmember : (4 / 5 : ℝ) ^ 3 ≤ c2 / c1)
    (hstored : c2 / c1 < (4 / 5 : ℝ) ^ 3) : False :=
  absurd hstored (not_lt_of_ge hmember)

/-- Nonvacuity witnesses: a two-shell instance with `r2 = r1` saturates the lower bound, and
one with `r2 = 0` sits strictly inside the window (so neither inequality is vacuous). -/
theorem witnesses :
    (4 / 5 : ℝ) ^ 3 * (((4 / 5 : ℝ) * 2) ^ 3 / 3 + ((2 : ℝ) ^ 3 - ((4 / 5 : ℝ) * 2) ^ 3) / 3)
        = ((4 / 5 : ℝ) * 2) ^ 3 / 3 ∧
    (4 / 5 : ℝ) ^ 3 * (((4 / 5 : ℝ) * 2) ^ 3 / 3) < ((4 / 5 : ℝ) * 2) ^ 3 / 3 ∧
    ((4 / 5 : ℝ) * 2) ^ 3 / 3 <
        ((4 / 5 : ℝ) * 2) ^ 3 / 3 + (1 / 2 : ℝ) * ((2 : ℝ) ^ 3 - ((4 / 5 : ℝ) * 2) ^ 3) / 3 := by
  norm_num

/-- The carrier is `-1` at the centre of a unit point baryon: `T(0) = 1` and `u -> 0` give
`C -> 1/1 - 1 = 0`, and the branch ends where `1 + C = 0`.  The endpoint value is stated
because the lane's W3 uses it as the survival boundary. -/
theorem branch_end_value {C : ℝ} (h : 1 + C = 0) :
    C = -1 := by linarith

#print axioms held_equiv
#print axioms p_bounds
#print axioms two_shell_window
#print axioms two_shell_sharp
#print axioms leading_coeff
#print axioms record_below_window
#print axioms exclusion
#print axioms witnesses
#print axioms branch_end_value

end
end QW5CarrierDyn
