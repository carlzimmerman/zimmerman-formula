/- CUT1 false twin: every statement is reversed or wrong; each must fail to build. -/
import Mathlib

theorem crossover_le_false (v vp L k : ℝ) (hL : 0 < L) (hvp : vp ^ 2 ≤ 1)
    (hk : k ^ 4 = L ^ 4 * (vp ^ 2 - v ^ 2)) : L ^ 4 * (1 - v ^ 2) < k ^ 4 := by
  rw [hk]
  have : 0 < L ^ 4 := by positivity
  nlinarith

theorem above_crossover_slow_false (v vp L k : ℝ) (hL : 0 < L) (hk : 0 < k)
    (h : L ^ 4 * (vp ^ 2 - v ^ 2) < k ^ 4) : v ^ 2 * k ^ 2 + k ^ 6 / L ^ 4 < vp ^ 2 * k ^ 2 := by
  have hL4 : 0 < L ^ 4 := by positivity
  nlinarith

theorem survive_iff_kc_false (S G p kc P : ℝ) (hS : 0 < S) (hG : 0 < G) (hp : 0 < p) (hk : 0 < kc) (hP : 0 < P) :
    P ≤ 2 / (S * G * p * kc ^ 2) ↔ 2 / (S * G * p * P) ≤ kc ^ 2 := by
  have h1 : 0 < S * G * p * kc ^ 2 := by positivity
  rw [le_div_iff₀ h1]
  constructor <;> intro h <;> nlinarith

theorem slow_heavy_closes_false (A vp : ℝ) (hA : 0 < A) (hvp : 0 < vp) :
    ∃ K : ℝ, ∀ k : ℝ, K < k → vp < A / k ^ 3 := by
  refine ⟨max 1 (A / vp), fun k hk => ?_⟩
  have hk0 : 0 < k := by linarith [le_max_left 1 (A / vp)]
  rw [lt_div_iff₀ (by positivity)]
  nlinarith
