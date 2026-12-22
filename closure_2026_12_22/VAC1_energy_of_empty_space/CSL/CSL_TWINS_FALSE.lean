import Mathlib
/-! Altered copies of the statements in CSL.lean, each proved false. -/
open Real
namespace CSLTwins
/-- the curvature is not `2 A` -/
theorem one_clock_false : ¬ ∀ A Q : ℝ, A * ((Q ^ 2 - 1) ^ 2 - 1) = -A + 2 * A * (Q - 1) ^ 2 + A * (Q - 1) ^ 3 * (Q + 3) := by
  intro h; have := h 1 2; norm_num at this
/-- without the limit on the surroundings a dense body is possible -/
theorem no_clump_false : ¬ ∀ xi xo d : ℝ, 0 ≤ xi → 0 ≤ xo → 0 ≤ d → d ≤ 1 / 10 →
    xi / (1 + xi) * (1 - d) ^ 2 = xo / (1 + xo) → xi < (1.3:ℝ) ^ 2 := by
  intro h; have := h 100 100 0 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this
/-- the bound fails at redshift 100 -/
theorem born_late_false : ¬ ∀ r : ℝ, 0.38 ≤ r → 5e8 < r * (1 + 100) ^ 3 := by
  intro h; have := h 0.38 le_rfl; norm_num at this
theorem drop_out_ratio_false : ¬ ∀ e r : ℝ, e < 3 → r = e / (3 - e) → e = r / (1 + r) := by
  intro h; have := h 1 (1/2) (by norm_num) (by norm_num); norm_num at this
/-- the total matter cannot be kept if ordinary matter is also kept: with both fixed the ratio is fixed -/
theorem no_link_false : ¬ ∀ B C R : ℝ, 0 < B → 0 < C → 0 < R → ∃ C' : ℝ, C' / B = R ∧ B + C' = B + C := by
  intro h; obtain ⟨C', h1, h2⟩ := h 1 1 2 (by norm_num) (by norm_num) (by norm_num)
  have : C' = 1 := by linarith
  rw [this] at h1; norm_num at h1
/-- without the limit on `k` the moment `c H = a0` exists -/
theorem never_reached_false : ¬ ∀ k H v : ℝ, 0 < v → 0 < H → H ^ 2 = 8 * π * 1 / 3 * (0 + v) → k * 1 * sqrt (1 * v) < 1 * H := by
  intro h
  have := h (sqrt (8 * π / 3)) (sqrt (8 * π / 3)) 1 one_pos (by positivity) (by rw [sq_sqrt (by positivity)]; ring)
  simp at this
end CSLTwins
#print axioms CSLTwins.never_reached_false
