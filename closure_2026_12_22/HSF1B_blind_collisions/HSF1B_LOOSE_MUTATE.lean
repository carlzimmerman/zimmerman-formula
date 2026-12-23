import Mathlib

/-!
# HSF1B addendum B1, WITH ITS WRONG TWIN BELOW (every statement ending in _WRONG is false): loose charge has a resting place of its own

`N` is the pull of ordinary matter over a0, `y` the pull of the charge inside over a0, `t` the term's share theta. Where the clock is not held the term cuts the flux to `(1 - t) u/(1+u)`; push meets pull at `u = y + N`.
So a loose charge rests when `y (1 + y + N) = (1 - t)(y + N)`. At `t = 0` this is the law.
Lean certifies that the conclusions follow from the premises, not that nature uses this term, nor that a galaxy starts loose.

1. `rest_quadratic`. 2. `rest_exists`. 3. `rest_unique`. 4. `law_at_zero`: at `t = 0` the pull `g = y + N` obeys `g^2 = N (1 + g)`. 5. `loose_at_most`: `t y <= (1 - t) N`. 6. `a_quarter`: at theta 0.8 the charge's pull is at most a quarter of the ordinary matter's.
7. `loose_at_least`: and it comes near that value where the pull is weak. 8. `more_theta_less`: the larger theta, the less rests. 9. `loose_below_law`: always less than the law asks.
-/

namespace HSF1BLoose

/-- a loose charge at rest -/
def Rest (t N y : ℝ) : Prop := 0 ≤ y ∧ y * (1 + y + N) = (1 - t) * (y + N)

theorem rest_quadratic {t N y : ℝ} : Rest t N y ↔ 0 ≤ y ∧ y ^ 2 + (N + t) * y - (1 - t) * N = 0 := by
  unfold Rest
  constructor
  · rintro ⟨h0, h⟩
    exact ⟨h0, by linarith [h, (by ring : y * (1 + y + N) - (1 - t) * (y + N) = y ^ 2 + (N + t) * y - (1 - t) * N)]⟩
  · rintro ⟨h0, h⟩
    exact ⟨h0, by linarith [h, (by ring : y * (1 + y + N) - (1 - t) * (y + N) = y ^ 2 + (N + t) * y - (1 - t) * N)]⟩

theorem rest_exists {t N : ℝ} (h0 : 0 ≤ t) (h1 : t < 1) (hN : 0 < N) : ∃ y, Rest t N y ∧ 0 < y := by
  have hp : 0 < 4 * (1 - t) * N := by
    have : 0 < 1 - t := by linarith
    positivity
  have hs : 0 ≤ (N + t) ^ 2 + 4 * (1 - t) * N := by positivity
  have hsq := Real.sq_sqrt hs
  have hlt : N + t < Real.sqrt ((N + t) ^ 2 + 4 * (1 - t) * N) := by
    apply Real.lt_sqrt_of_sq_lt
    linarith
  refine ⟨(-(N + t) + Real.sqrt ((N + t) ^ 2 + 4 * (1 - t) * N)) / 2, rest_quadratic.2 ⟨by linarith, ?_⟩, by linarith⟩
  nlinarith [hsq]

theorem rest_unique {t N y z : ℝ} (h0 : 0 ≤ t) (hN : 0 < N) (hy : Rest t N y) (hz : Rest t N z) : y = z := by
  obtain ⟨y0, ey⟩ := rest_quadratic.1 hy
  obtain ⟨z0, ez⟩ := rest_quadratic.1 hz
  have h : (y - z) * (y + z + N + t) = 0 := by linarith [(by ring : (y - z) * (y + z + N + t) = (y ^ 2 + (N + t) * y - (1 - t) * N) - (z ^ 2 + (N + t) * z - (1 - t) * N))]
  rcases mul_eq_zero.1 h with h | h
  · linarith
  · linarith

theorem law_at_zero {N y : ℝ} (hy : Rest 0 N y) : (y + N) ^ 2 = N * (1 + (y + N)) := by
  obtain ⟨_, e⟩ := rest_quadratic.1 hy
  linarith [(by ring : (y + N) ^ 2 - N * (1 + (y + N)) = y ^ 2 + (N + 0) * y - (1 - 0) * N)]

theorem loose_at_most {t N y : ℝ} (hN : 0 ≤ N) (hy : Rest t N y) : t * y ≤ (1 - t) * N := by
  obtain ⟨y0, e⟩ := rest_quadratic.1 hy
  nlinarith [mul_nonneg hN y0, sq_nonneg y]

theorem a_quarter {N y : ℝ} (hN : 0 ≤ N) (hy : Rest (4 / 5) N y) : y ≤ N / 4 := by
  have := loose_at_most hN hy
  linarith

theorem loose_at_least {t N y : ℝ} (h0 : 0 < t) (hN : 0 ≤ N) (hy : Rest t N y) : t * (1 - t) * N ≤ (N + t ^ 2) * y := by
  have h := loose_at_most hN hy
  obtain ⟨y0, e⟩ := rest_quadratic.1 hy
  nlinarith [mul_le_mul_of_nonneg_right h y0]

theorem more_theta_less {s t N y z : ℝ} (hs : 0 ≤ s) (hst : s < t) (hN : 0 < N) (hy : Rest t N y) (hz : Rest s N z) : y < z := by
  obtain ⟨y0, ey⟩ := rest_quadratic.1 hy
  obtain ⟨z0, ez⟩ := rest_quadratic.1 hz
  by_contra hcon
  have hle : z ≤ y := not_lt.1 hcon
  have h1 : (y - z) * (y + z + N + s) = -((t - s) * (y + N)) := by linarith [(by ring : (y - z) * (y + z + N + s) + (t - s) * (y + N) = (y ^ 2 + (N + t) * y - (1 - t) * N) - (z ^ 2 + (N + s) * z - (1 - s) * N))]
  have h2 : 0 ≤ (y - z) * (y + z + N + s) := mul_nonneg (by linarith) (by linarith)
  have h3 : 0 < (t - s) * (y + N) := mul_pos (by linarith) (by linarith)
  linarith

theorem loose_below_law {t N y z : ℝ} (ht : 0 < t) (hN : 0 < N) (hy : Rest t N y) (hz : Rest 0 N z) : y < z :=
  more_theta_less le_rfl ht hN hy hz

/-! ## the wrong twin -/

theorem rest_quadratic_WRONG {t N y : ℝ} : Rest t N y ↔ 0 ≤ y ∧ y ^ 2 + (N - t) * y - (1 - t) * N = 0 := by
  unfold Rest
  constructor
  · rintro ⟨h0, h⟩
    exact ⟨h0, by linarith [h, (by ring : y * (1 + y + N) - (1 - t) * (y + N) = y ^ 2 + (N + t) * y - (1 - t) * N)]⟩
  · rintro ⟨h0, h⟩
    exact ⟨h0, by linarith [h, (by ring : y * (1 + y + N) - (1 - t) * (y + N) = y ^ 2 + (N + t) * y - (1 - t) * N)]⟩

theorem rest_exists_WRONG {t N : ℝ} (h0 : 0 ≤ t) (h1 : t < 1) (hN : 0 < N) : ∃ y, Rest t N y ∧ y < 0 := by
  have hp : 0 < 4 * (1 - t) * N := by
    have : 0 < 1 - t := by linarith
    positivity
  have hs : 0 ≤ (N + t) ^ 2 + 4 * (1 - t) * N := by positivity
  have hsq := Real.sq_sqrt hs
  have hlt : N + t < Real.sqrt ((N + t) ^ 2 + 4 * (1 - t) * N) := by
    apply Real.lt_sqrt_of_sq_lt
    linarith
  refine ⟨(-(N + t) + Real.sqrt ((N + t) ^ 2 + 4 * (1 - t) * N)) / 2, rest_quadratic.2 ⟨by linarith, ?_⟩, by linarith⟩
  nlinarith [hsq]

theorem rest_unique_WRONG {t N y z : ℝ} (h0 : 0 ≤ t) (hN : 0 < N) (hy : Rest t N y) (hz : Rest t N z) : y = z + 1 := by
  obtain ⟨y0, ey⟩ := rest_quadratic.1 hy
  obtain ⟨z0, ez⟩ := rest_quadratic.1 hz
  have h : (y - z) * (y + z + N + t) = 0 := by linarith [(by ring : (y - z) * (y + z + N + t) = (y ^ 2 + (N + t) * y - (1 - t) * N) - (z ^ 2 + (N + t) * z - (1 - t) * N))]
  rcases mul_eq_zero.1 h with h | h
  · linarith
  · linarith

theorem law_at_zero_WRONG {N y : ℝ} (hy : Rest 0 N y) : (y + N) ^ 2 = N * (2 + (y + N)) := by
  obtain ⟨_, e⟩ := rest_quadratic.1 hy
  linarith [(by ring : (y + N) ^ 2 - N * (1 + (y + N)) = y ^ 2 + (N + 0) * y - (1 - 0) * N)]

theorem loose_at_most_WRONG {t N y : ℝ} (hN : 0 ≤ N) (hy : Rest t N y) : y ≤ t * (1 - t) * N := by
  obtain ⟨y0, e⟩ := rest_quadratic.1 hy
  nlinarith [mul_nonneg hN y0, sq_nonneg y]

theorem a_quarter_WRONG {N y : ℝ} (hN : 0 ≤ N) (hy : Rest (4 / 5) N y) : y ≤ N / 5 := by
  have := loose_at_most hN hy
  linarith

theorem loose_at_least_WRONG {t N y : ℝ} (h0 : 0 < t) (hN : 0 ≤ N) (hy : Rest t N y) : (1 - t) * N ≤ (N + t ^ 2) * y := by
  have h := loose_at_most hN hy
  obtain ⟨y0, e⟩ := rest_quadratic.1 hy
  nlinarith [mul_le_mul_of_nonneg_right h y0]

theorem more_theta_less_WRONG {s t N y z : ℝ} (hs : 0 ≤ s) (hst : s < t) (hN : 0 < N) (hy : Rest t N y) (hz : Rest s N z) : z < y := by
  obtain ⟨y0, ey⟩ := rest_quadratic.1 hy
  obtain ⟨z0, ez⟩ := rest_quadratic.1 hz
  by_contra hcon
  have hle : z ≤ y := not_lt.1 hcon
  have h1 : (y - z) * (y + z + N + s) = -((t - s) * (y + N)) := by linarith [(by ring : (y - z) * (y + z + N + s) + (t - s) * (y + N) = (y ^ 2 + (N + t) * y - (1 - t) * N) - (z ^ 2 + (N + s) * z - (1 - s) * N))]
  have h2 : 0 ≤ (y - z) * (y + z + N + s) := mul_nonneg (by linarith) (by linarith)
  have h3 : 0 < (t - s) * (y + N) := mul_pos (by linarith) (by linarith)
  linarith

theorem loose_below_law_WRONG {t N y z : ℝ} (ht : 0 < t) (hN : 0 < N) (hy : Rest t N y) (hz : Rest 0 N z) : z < y :=
  more_theta_less le_rfl ht hN hy hz

end HSF1BLoose
