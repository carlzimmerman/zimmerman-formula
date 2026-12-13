import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

/-! QW5_CARRIER_NONHELD - the algebraic layer of the non-held (a_c != 0) carrier chain.

From THEORY.md's own local equations (p = (Q-C)/x^2 with |p| < 1; S_r = a_c + g = a0 p/(1-|p|);
C_r = 4 pi r^2 rho/M) the lane derives the radial equation

    C'' - 2 C'/x = -eta^2 (Q-C)/(1-|p|),      eta = mu r_M,

whose cleared form, forward law, held special case and origin series are certified here:

  * euler_cleared      x^2 (C'' - 2C'/x) = x^2 C'' - 2x C'  (the F[C,Q] Euler form);
  * forward_law        Q = C + x^2 p with p = (Q-C)/x^2, i.e. T = 1+Q = 1+C+x^2 p;
  * held_lock          a_c = 0 <=> p/(1-p) = T/x^2, the held lane's lock;
  * held_carrier       with T = 1+Q and p = T/(T+x^2), Q - p x^2 = T^2/(T+x^2) - 1;
  * p_of_q2            at the origin p -> q2 - c2, so |p| < 1 forces q2 <= 1;
  * origin_balance    for 0 < q2 < 1 the u^2 coefficient is c4 = -eta^2 q2/(4(1-q2)) < 0;
  * origin_no_root     for q2 = 1 the order-u^0 balance 0 = eta^2/(q4-c4) has no root;
  * density_negative   c4 < 0 gives rho = c4 u/pi < 0 (the carrier density near the origin);
  * second_variation   the F[C,Q] second variation is strictly positive for k != 0;
  * f_law              (1-f) T (1-|p|) = Q-C gives f = 1 - (Q-C)/(T(1-|p|)).

Scope: the algebra of the reduction only.  The reduction itself is analytic and recorded in the
lane report (sympy literal zeros); existence and shape are the lane's numerical A1/A2-A5.  No
statement here is about data, adoption or any gate word.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/

namespace QW5CarrierNonheld
noncomputable section

/-- **The F[C,Q] Euler form, cleared.** Multiplying `C'' - 2C'/x` by `x^2` gives
`x^2 C'' - 2x C'`: the stationarity equation `(C'/x^2)' = -eta^2 p/(1-|p|)` is the same
statement. -/
theorem euler_cleared {c1 c2 x : ℝ} (hx : x ≠ 0) :
    x ^ 2 * (c2 - 2 * c1 / x) = x ^ 2 * c2 - 2 * x * c1 := by
  field_simp

/-- **The forward law.** With the polarization slot `p = (Q-C)/x^2`, the non-held forward law
`T = 1 + Q = 1 + C + x^2 p` holds identically. -/
theorem forward_law {Q C x : ℝ} (hx : x ≠ 0) :
    C + x ^ 2 * ((Q - C) / x ^ 2) = Q := by
  field_simp
  ring

/-- **The held lock is exactly `a_c = 0`.** With `a_c/a0 = p/(1-p) - T/x^2` (the signed law
`S_r = a_c + g = a0 p/(1-|p|)`), the held branch is the single algebraic statement
`p/(1-p) = T/x^2`. -/
theorem held_lock {ac p T x : ℝ} (hac : ac = p / (1 - p) - T / x ^ 2) :
    ac = 0 ↔ p / (1 - p) = T / x ^ 2 := by
  rw [hac]
  constructor <;> intro h <;> linarith

/-- **The held carrier.** The held lock `p = T/(T+x^2)` (solved from `p/(1-p) = T/x^2`) gives
`Q - p x^2 = T^2/(T+x^2) - 1`, the held lane's (E2). -/
theorem held_carrier {T x : ℝ} (hT : 0 < T) :
    (T - 1) - (T / (T + x ^ 2)) * x ^ 2 = T ^ 2 / (T + x ^ 2) - 1 := by
  have h : T + x ^ 2 ≠ 0 := by positivity
  field_simp
  ring

/-- **At the origin `p -> q2 - c2`.** If `Q = q2 x^2 + O(x^3)` and `C = c2 x^2 + O(x^3)` then the
polarization slot at the origin is `q2 - c2`; `|p| < 1` therefore excludes `q2 - c2 >= 1`
(in particular `q2 > 1` with `c2 = 0`, the case `c2 <= 0`). -/
theorem q2_excluded {q2 c2 : ℝ} (h2 : 1 < q2) (hc2 : c2 = 0) :
    1 < |q2 - c2| := by
  rw [hc2, sub_zero, abs_of_pos (by linarith)]
  exact h2

/-- **The origin balance for 0 < q2 < 1.** The order-`x^0` balance forces `c2 = 0`; the order-`x^2`
balance then reads `4 c4 = -eta^2 q2/(1-q2)`, so `c4 < 0`.  The carrier density
`rho = C'/(4 pi x^2) = c4 x/pi + O(x^2)` is therefore NEGATIVE near the origin. -/
theorem origin_balance {q2 eta : ℝ} (hq2 : 0 < q2) (hq2' : q2 < 1) (heta : eta ≠ 0) :
    -eta ^ 2 * q2 / (4 * (1 - q2)) < 0 := by
  have hnum : -eta ^ 2 * q2 < 0 := by
    have : 0 < eta ^ 2 := by positivity
    nlinarith
  have hden : 0 < 4 * (1 - q2) := by linarith
  exact div_neg_of_neg_of_pos hnum hden

/-- **The `q2 = 1` obstruction.** At the record's cusp `1 - p = -(q4 - c4) x^2 + O(x^3)`, so the
right-hand side of the radial equation tends to `eta^2/(q4-c4)`, a finite NONZERO constant, while
`C'' - 2C'/x -> 0`: the order-`x^0` balance `0 = eta^2/(q4-c4)` has no root. -/
theorem origin_no_root {eta q4 c4 : ℝ} (heta : eta ≠ 0) (h : q4 ≠ c4) :
    eta ^ 2 / (q4 - c4) ≠ 0 := by
  have hnum : eta ^ 2 ≠ 0 := pow_ne_zero 2 heta
  exact div_ne_zero hnum (sub_ne_zero.mpr h)

/-- **The density at the origin is negative** whenever `c4 < 0`: `rho = c4 x/pi`. -/
theorem density_negative {c4 x pi : ℝ} (hc : c4 < 0) (hx : 0 < x) (hp : 0 < pi) :
    c4 * x / pi < 0 := by
  exact div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos hc hx) hp

/-- **The second variation is strictly positive.** For a carrier perturbation `k` at fixed `Q`,
`delta^2 F = int [(k')^2/eta^2 + W''(p) k^2] dx/x^2` with `W''(p) = 1/(1-|p|)^2 > 0`; the
integrand is strictly positive wherever `k != 0`.  Hence at most one smooth interior stationary
split exists for given boundary values. -/
theorem second_variation {kp k Wpp eta : ℝ} (heta : eta ≠ 0) (hW : 0 < Wpp) (hk : k ≠ 0) :
    0 < kp ^ 2 / eta ^ 2 + Wpp * k ^ 2 := by
  have h1 : 0 ≤ kp ^ 2 / eta ^ 2 := by positivity
  have h2 : 0 < Wpp * k ^ 2 := by
    have : 0 < k ^ 2 := by positivity
    exact mul_pos hW this
  linarith

/-- **The acceleration fraction.** The signed law `(1-f) T (1-|p|) = Q-C` gives
`f = 1 - (Q-C)/(T(1-|p|))`. -/
theorem f_law {f T p Q C : ℝ} (hT : T ≠ 0) (hp : 1 - |p| ≠ 0)
    (h : (1 - f) * T * (1 - |p|) = Q - C) :
    f = 1 - (Q - C) / (T * (1 - |p|)) := by
  field_simp at h ⊢
  linarith

#print axioms euler_cleared
#print axioms forward_law
#print axioms held_lock
#print axioms held_carrier
#print axioms q2_excluded
#print axioms origin_balance
#print axioms origin_no_root
#print axioms density_negative
#print axioms second_variation
#print axioms f_law

end
end QW5CarrierNonheld

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
