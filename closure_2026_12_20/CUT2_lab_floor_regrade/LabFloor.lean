/-
CUT2: the finite statements behind the re-graded lab floor of CUT1's window.
Static scalar block of LVUV1's UV operators, t = (hbar c k / Lambda)^4, lapse n, metric zeta, source rho:
  quadratic form (k^2/4) [t n^2 + 4 n zeta + (2 - 6 t) zeta^2] - rho n.
(a)  its two stationarity equations give k^2 (1 - t/2 + 3 t^2/2) n = -rho (1 - 3 t);
(a') hence, for k != 0, n = -(rho / k^2) F with F = (1 - 3 t)/(1 - t/2 + 3 t^2/2)   (corollary of (a) and (b));
(b)  the denominator has no real zero: 1 - t/2 + 3 t^2/2 >= 23/24;
(c)  the response changes sign at t = 1/3: F < 0 for t > 1/3 (and F = 1 at t = 0);
(d)  the window is closed downward: if the loss distance is c / Lambda^2 with c > 0 and a path L is survived at
     Lambda2, it is survived at every Lambda1 <= Lambda2.
Premises are hypotheses; no axiom declarations. Information only; frozen v3s kappa = 1/2 FITTED.
The numerical instances at the end use the graded run's numbers and were added after the run.
-/
import Mathlib

theorem static_block (k t n ζ ρ : ℝ)
    (h1 : k ^ 2 / 4 * (2 * t * n + 4 * ζ) = ρ) (h2 : 4 * n + 2 * (2 - 6 * t) * ζ = 0) :
    k ^ 2 * (1 - t / 2 + 3 * t ^ 2 / 2) * n = -ρ * (1 - 3 * t) := by
  linear_combination (-(1 - 3 * t)) * h1 + (k ^ 2 / 4) * h2

theorem denominator_ge (t : ℝ) : 23 / 24 ≤ 1 - t / 2 + 3 * t ^ 2 / 2 := by
  nlinarith [sq_nonneg (t - 1 / 6)]

theorem static_response (k t n ζ ρ : ℝ) (hk : k ≠ 0)
    (h1 : k ^ 2 / 4 * (2 * t * n + 4 * ζ) = ρ) (h2 : 4 * n + 2 * (2 - 6 * t) * ζ = 0) :
    n = -(ρ / k ^ 2) * ((1 - 3 * t) / (1 - t / 2 + 3 * t ^ 2 / 2)) := by
  have hD : (1 - t / 2 + 3 * t ^ 2 / 2) ≠ 0 := by
    have := denominator_ge t
    intro h
    rw [h] at this
    norm_num at this
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  have h := static_block k t n ζ ρ h1 h2
  have hkD : k ^ 2 * (1 - t / 2 + 3 * t ^ 2 / 2) ≠ 0 := mul_ne_zero hk2 hD
  have hn : n = -ρ * (1 - 3 * t) / (k ^ 2 * (1 - t / 2 + 3 * t ^ 2 / 2)) := by
    rw [eq_div_iff hkD]
    linear_combination h
  rw [hn, ← neg_div, div_mul_div_comm]

theorem response_at_zero : (1 - 3 * (0 : ℝ)) / (1 - (0 : ℝ) / 2 + 3 * (0 : ℝ) ^ 2 / 2) = 1 := by
  norm_num

theorem response_negative (t : ℝ) (ht : 1 / 3 < t) : (1 - 3 * t) / (1 - t / 2 + 3 * t ^ 2 / 2) < 0 := by
  have hD : 0 < 1 - t / 2 + 3 * t ^ 2 / 2 := by
    have := denominator_ge t
    linarith
  exact div_neg_of_neg_of_pos (by linarith) hD

theorem window_closed_downward (c L Λ1 Λ2 : ℝ) (hc : 0 < c) (h1 : 0 < Λ1) (h12 : Λ1 ≤ Λ2)
    (h : L < c / Λ2 ^ 2) : L < c / Λ1 ^ 2 := by
  have hsq : Λ1 ^ 2 ≤ Λ2 ^ 2 := by nlinarith
  have hle : c / Λ2 ^ 2 ≤ c / Λ1 ^ 2 := div_le_div_of_nonneg_left hc.le (by positivity) hsq
  exact lt_of_lt_of_le h hle

/-- The bound of (b) is attained at t = 1/6. -/
theorem denominator_min : 1 - (1 / 6 : ℝ) / 2 + 3 * (1 / 6 : ℝ) ^ 2 / 2 = 23 / 24 := by
  norm_num

/-- Instance, added after the run: the marker 12.205 meV lies above the old floor and below CUT1's edge bracket. -/
theorem marker_between : (5.1121e-3 : ℝ) < 12.205e-3 ∧ (12.205e-3 : ℝ) < 2.371 := by
  constructor <;> norm_num

/-- Instance, added after the run: CUT1's smallest loss distance at 1 eV is 2.1245e25 m, which exceeds 100 Mpc
(3.086e24 m); by (d) the same path is survived at the marker. -/
theorem survives_at_marker : (3.086e24 : ℝ) < 2.1245e25 / (12.205e-3 : ℝ) ^ 2 :=
  window_closed_downward 2.1245e25 3.086e24 12.205e-3 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num)

#print axioms denominator_min
#print axioms marker_between
#print axioms survives_at_marker
#print axioms static_block
#print axioms denominator_ge
#print axioms static_response
#print axioms response_at_zero
#print axioms response_negative
#print axioms window_closed_downward
