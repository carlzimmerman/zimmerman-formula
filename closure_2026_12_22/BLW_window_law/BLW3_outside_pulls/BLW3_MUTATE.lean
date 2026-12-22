import Mathlib

/-!
# TWIN with altered, false statements: must NOT compile. BLW3: outside pulls in the window law (sharp balls)

Lean certifies that the conclusions follow from the premises, not the premises (the ball energy, the data, the numbers).
In the deep regime a ball that holds a mass `p` answers with the root of `p`.
-/

namespace BLW3
open Real

/-- **Momentum.** An energy that does not change when all bodies are moved together exerts no force on the whole. -/
theorem no_force_on_the_whole {n : ℕ} (U : (Fin n → ℝ) → ℝ) (U' : (Fin n → ℝ) →L[ℝ] ℝ) (x : Fin n → ℝ)
    (hU : HasFDerivAt U U' x) (shift : ∀ t : ℝ, U (x + t • fun _ => (1 : ℝ)) = U x) :
    ∑ i, U' (Pi.single i 1) = 1 := by
  have hline : HasDerivAt (fun t : ℝ => x + t • fun _ : Fin n => (1 : ℝ)) (fun _ => (1 : ℝ)) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (fun _ : Fin n => (1 : ℝ))).const_add x
  have hU0 : HasFDerivAt U U' (x + (0 : ℝ) • fun _ : Fin n => (1 : ℝ)) := by simpa using hU
  have h1 : HasDerivAt (fun t : ℝ => U (x + t • fun _ : Fin n => (1 : ℝ))) (U' (fun _ => 1)) 0 :=
    hU0.comp_hasDerivAt (0 : ℝ) hline
  have h2 : HasDerivAt (fun t : ℝ => U (x + t • fun _ : Fin n => (1 : ℝ))) 0 0 := by
    simp only [shift]; exact hasDerivAt_const _ _
  have h3 : U' (fun _ => 1) = 0 := h1.unique h2
  rw [← map_sum, Finset.univ_sum_single]; exact h3

/-- **A ball that holds both gives less than the two apart.** -/
theorem shared_ball_gives_less (p m : ℝ) (hp : 0 < p) (hm : 0 < m) : sqrt p + sqrt m < sqrt (p + m) := by
  have h1 := sqrt_pos.mpr hp; have h2 := sqrt_pos.mpr hm
  rw [sqrt_lt' (by positivity)]
  nlinarith [sq_sqrt hp.le, sq_sqrt hm.le, mul_pos h1 h2]

/-- **The loss is bounded by the system's own share,** however heavy the neighbour. -/
theorem loss_bounded (p m : ℝ) (hp : 0 ≤ p) : sqrt p + sqrt m - sqrt (p + m) ≤ sqrt p / 4 := by
  have := sqrt_le_sqrt (show m ≤ p + m by linarith); linarith

/-- **The rim is pushed harder than the middle:** the less of the disc a ball holds, the more a neighbour in it adds. -/
theorem less_disc_more_push (p q m : ℝ) (hp : 0 ≤ p) (hpq : p < q) (hm : 0 < m) :
    sqrt (p + m) - sqrt p < sqrt (q + m) - sqrt q := by
  have hq : 0 < q := lt_of_le_of_lt hp hpq
  have a : sqrt p < sqrt q := sqrt_lt_sqrt hp hpq
  have b : sqrt (p + m) < sqrt (q + m) := sqrt_lt_sqrt (by linarith) (by linarith)
  have hp0 := sqrt_nonneg p
  have hpm : sqrt p < sqrt (p + m) := sqrt_lt_sqrt hp (by linarith)
  have hqm : sqrt q < sqrt (q + m) := sqrt_lt_sqrt hq.le (by linarith)
  have e1 : (sqrt (p + m) - sqrt p) * (sqrt (p + m) + sqrt p) = m := by
    nlinarith [sq_sqrt hp, sq_sqrt (show 0 ≤ p + m by linarith)]
  have e2 : (sqrt (q + m) - sqrt q) * (sqrt (q + m) + sqrt q) = m := by
    nlinarith [sq_sqrt hq.le, sq_sqrt (show 0 ≤ q + m by linarith)]
  by_contra h
  push_neg at h
  have : m < m := by
    calc m = (sqrt (p + m) - sqrt p) * (sqrt (p + m) + sqrt p) := e1.symm
      _ < (sqrt (p + m) - sqrt p) * (sqrt (q + m) + sqrt q) :=
          mul_lt_mul_of_pos_left (by linarith) (by linarith)
      _ ≤ (sqrt (q + m) - sqrt q) * (sqrt (q + m) + sqrt q) :=
          mul_le_mul_of_nonneg_right h (by linarith)
      _ = m := e2
  exact lt_irrefl _ this

/-- **First order is not a tide.** A leftover of at least `k d` is not bounded by any multiple of `d ^ 2`, let alone `d ^ 3`. -/
theorem first_order_is_no_tide (f : ℝ → ℝ) (k : ℝ) (hk : 0 < k) (h : ∀ d, 0 < d → d < 1 → k * d ≤ f d) :
    ¬ ∃ c : ℝ, ∀ d, 0 < d → d < 1 → f d ≤ c * d := by
  rintro ⟨c, hc⟩
  have hpos : 0 < k / (2 * (|c| + k)) := by positivity
  have hlt : k / (2 * (|c| + k)) < 1 := by
    rw [div_lt_one (by positivity)]; linarith [abs_nonneg c]
  set d := k / (2 * (|c| + k)) with hd
  have h1 := (h d hpos hlt).trans (hc d hpos hlt)
  have h2 : k ≤ c * d := by nlinarith
  have h3 : (|c| + k) * d = k / 2 := by rw [hd]; field_simp
  nlinarith [le_abs_self c, mul_pos hk hpos]

/-- **The Sun alone.** The constant pull `(3/4) v / L` left by a sharp edge at `L` stays below a limit `b` only if `L` is large enough. -/
theorem sun_alone (v L b : ℝ) (hL : 0 < L) (hb : 0 < b) : 3 / 4 * v / L ≤ b ↔ L ≤ 3 / 4 * v / b := by
  rw [div_le_iff₀ hL, div_le_iff₀ hb, mul_comm b L]

end BLW3

#print axioms BLW3.no_force_on_the_whole
#print axioms BLW3.shared_ball_gives_less
#print axioms BLW3.loss_bounded
#print axioms BLW3.less_disc_more_push
#print axioms BLW3.first_order_is_no_tide
#print axioms BLW3.sun_alone
