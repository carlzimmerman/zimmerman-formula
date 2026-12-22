import Mathlib
/-!
BRC2: three exact statements used in RESULT.md. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED inputs elsewhere.
Lean certifies that the conclusions follow from the premises, not the premises.

1. `centre_factor_rises`: the second factor of D, (x/(x+a))^(3/2), has a logarithm whose slope in x is (3/2)(1 - x/(x+a))/x, and that is positive. Adding matter raises D and lowers the energy -D V, so this part of the push pulls inward.
2. `push_left_over`: if the push p that comes from D is stronger than the pull that is asked for, no kernel K that is never negative gives the pull asked for; what is left over is at least p - target.
3. `cut_leaves_push`: inside the smallest ball the direct pull is zero, so the whole extra pull there is the push.
-/
namespace BRC2

theorem centre_factor_rises {x a : ℝ} (hx : 0 < x) (ha : 0 < a) :
    HasDerivAt (fun y => (3/2 : ℝ) * (Real.log y - Real.log (y + a))) ((3/2 : ℝ) * (1 - x / (x + a)) / x) x ∧ 0 < (3/2 : ℝ) * (1 - x / (x + a)) / x := by
  have hs : 0 < x + a := by linarith
  constructor
  · have h1 := Real.hasDerivAt_log hx.ne'
    have h2 := ((hasDerivAt_id x).add_const a).log hs.ne'
    have e : (3/2 : ℝ) * (1 - x / (x + a)) / x = 3/2 * (x⁻¹ - 1 / (x + a)) := by
      have k := hx.ne'
      have k2 := hs.ne'
      field_simp <;> ring
    rw [e]
    exact (h1.sub h2).const_mul (3/2 : ℝ)
  · have : x / (x + a) < 1 := (div_lt_one hs).2 (by linarith)
    exact div_pos (mul_pos (by norm_num) (by linarith)) hx

theorem push_left_over {K p target : ℝ} (hK : 0 ≤ K) (h : target < p) : K + p ≠ target ∧ p - target ≤ K + p - target := by
  constructor
  · intro e; linarith
  · linarith

/-- extra pull at distance `d` with smallest ball `L`: direct part `direct d` only when the ball of radius `d` exists -/
noncomputable def extra (direct push : ℝ → ℝ) (L d : ℝ) : ℝ := (if L < d then direct d else 0) + push d

theorem cut_leaves_push (direct push : ℝ → ℝ) {L d : ℝ} (h : d ≤ L) : extra direct push L d = push d := by
  simp [extra, not_lt.2 h]

end BRC2
