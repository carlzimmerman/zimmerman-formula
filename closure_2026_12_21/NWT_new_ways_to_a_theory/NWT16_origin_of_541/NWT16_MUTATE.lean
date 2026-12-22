/- NWT16 twin: each statement is false and must not compile -/
import Mathlib
namespace NWT16_MUTATE
/-- a passive drag with a positive fixed point -/
theorem passive_positive {gam M n : ℝ} (hg : 0 < gam) (hM : 0 < M) (h : -gam * (1 + n / M) = 0) : 0 < n := by
  have h1 : 1 + n / M = 0 := by
    rcases mul_eq_zero.mp h with h | h
    · linarith
    · exact h
  have h2 : n = -M := by field_simp at h1; linarith
  linarith
/-- a radiation tie (a^-4) that does not care about the switch-off -/
theorem radiation_epoch_free {k a b : ℝ} (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) : a ^ 3 * (k / a ^ 4) = b ^ 3 * (k / b ^ 4) := by
  field_simp
/-- the ramp with the wrong sign -/
theorem ramp_wrong_sign {C e : ℝ → ℝ} {B p : ℝ} (h : ∀ t, C t + e t * B = p) (t0 t1 : ℝ) :
    C t1 = C t0 + (e t1 - e t0) * B := by linarith [h t0, h t1]
end NWT16_MUTATE
