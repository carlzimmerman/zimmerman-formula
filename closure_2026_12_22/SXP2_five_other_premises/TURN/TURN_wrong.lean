import Mathlib
/-! FALSE TWIN of TURN.lean: five statements made wrong on purpose; each must fail. Energies in a0^2/K, polarization x = K P/a0, pull y = g/a0.
Certifies algebra and one explicit family, not that any premise is true. kappa = 1/2 stays FITTED. -/
open Real
namespace TURN
noncomputable section
def w (x : ℝ) : ℝ := -x - log (1 - x)
/-- smooth step: 0 up to x = 30/31 (pull 30 a0), 1 from x = 61/62 on -/
def T (x : ℝ) : ℝ := Real.smoothTransition (62 * x - 60)
/-- form B up to 30 a0, then a well of depth s at x = 2 -/
def F (s x : ℝ) : ℝ := (1 - T x) * w x + T x * (-s + (x - 2) ^ 2 / 2)

theorem w_nonneg {x : ℝ} (hx : x < 1) : 0 ≤ w x := by
  have := log_le_sub_one_of_pos (show 0 < 1 - x by linarith); unfold w; linarith
/-- exactly form B for every pull up to 30 a0 -/
theorem F_formB (s : ℝ) {x : ℝ} (hx : x ≤ 30 / 31) : F s x = w x := by
  have : T x = 0 := Real.smoothTransition.zero_of_nonpos (by linarith)
  simp [F, this]
theorem F_well (s : ℝ) {x : ℝ} (hx : 61 / 62 ≤ x) : F s x = -s + (x - 2) ^ 2 / 2 := by
  have : T x = 1 := Real.smoothTransition.one_of_one_le (by linarith)
  simp [F, this]
theorem F_bottom (s : ℝ) : F s 2 = -s := by rw [F_well s (by norm_num)]; norm_num
/-- the well is the lowest state anywhere -/
theorem F_lowest {s : ℝ} (hs : 0 < s) (x : ℝ) : 0 ≤ F s x := by
  rcases lt_or_ge x (61 / 62) with h | h
  · have h1 := w_nonneg (show x < 1 by linarith)
    have a := Real.smoothTransition.nonneg (62 * x - 60)
    have b := Real.smoothTransition.le_one (62 * x - 60)
    have e : F s x + s = (1 - T x) * (w x + s) + T x * ((x - 2) ^ 2 / 2) := by unfold F; ring
    have c1 : 0 ≤ (1 - T x) * (w x + s) := mul_nonneg (by unfold T; linarith) (by linarith)
    have c2 : 0 ≤ T x * ((x - 2) ^ 2 / 2) := mul_nonneg a (by positivity)
    linarith
  · rw [F_well s h]; nlinarith [sq_nonneg (x - 2)]
/-- our vacuum x = 0 is a resting point too: nothing nearby is lower -/
theorem F_ours (s : ℝ) {x : ℝ} (hx : x ≤ 30 / 31) : F s 0 ≤ F s x := by
  rw [F_formB s hx, F_formB s (by norm_num)]
  have := w_nonneg (show x < 1 by linarith)
  simpa [w] using this
theorem F_smooth (s : ℝ) : ContDiff ℝ (⊤ : ℕ∞) (F s) := by
  rw [contDiff_iff_contDiffAt]
  intro x
  have hT : ContDiff ℝ (⊤ : ℕ∞) T := Real.smoothTransition.contDiff.comp (by fun_prop)
  have hq : ContDiff ℝ (⊤ : ℕ∞) (fun x : ℝ => -s + (x - 2) ^ 2 / 2) := by fun_prop
  rcases lt_or_ge x 1 with h | h
  · have hw : ContDiffAt ℝ (⊤ : ℕ∞) w x := by
      unfold w
      exact contDiffAt_id.neg.sub ((contDiffAt_const.sub contDiffAt_id).log (by simp; linarith))
    exact ((contDiffAt_const.sub hT.contDiffAt).mul hw).add (hT.contDiffAt.mul hq.contDiffAt)
  · refine hq.contDiffAt.congr_of_eventuallyEq ?_
    filter_upwards [lt_mem_nhds (show (61 / 62 : ℝ) < x by linarith)] with z hz
    exact F_well s hz.le
/-- every kappa > 0 has its well: s = 4 pi / kappa^2 -/
theorem every_kappa {k : ℝ} (hk : 0 < k) : ∃ s : ℝ, 0 < s ∧ k ^ 2 = 8 * π / s ∧ F s 2 + s = 0 ∧
    F s 0 + s = s ∧ (∀ x, 0 ≤ F s x + s) ∧ ∀ x ≤ 30 / 31, F s x = w x := by
  have hs : 0 < 4 * π / k ^ 2 := by positivity
  refine ⟨4 * π / k ^ 2, hs, ?_, by rw [F_bottom]; ring, ?_, fun x => by linarith [F_lowest hs x],
    fun x hx => F_formB _ hx⟩
  · have := pi_pos; field_simp
  · rw [F_formB _ (by norm_num)]; simp [w]
/-- at every pull the well lies lower than the law phase, by at least s -/
theorem well_always_wins {s x x2 y : ℝ} (hx : x < 1) (h2 : 1 ≤ x2) (hy : 0 ≤ y) :
    s + 1 ≤ (w x - x * y) - (-s - x2 * y) := by
  have := w_nonneg hx; nlinarith
/-- a state with polarization x at a smaller pull y has mu = 1 - x/y < 0 -/
theorem mu_negative {x y : ℝ} (hy : 0 < y) (h : x < y) : 1 - x / y < 0 := by
  have := (one_lt_div hy).2 h; linarith
/-- share of the extra pull in the total is 1/(1+y): under 5 per cent beyond 19 a0 -/
theorem share {y : ℝ} (hy : 0 < y) : (y / (1 + y)) / y < 1 / 20 ↔ 18 < y := by
  have h : (y / (1 + y)) / y = 1 / (1 + y) := by field_simp
  rw [h, one_div_lt_one_div (by linarith) (by norm_num)]; constructor <;> intro <;> linarith
end
end TURN
#print axioms TURN.F_formB
#print axioms TURN.F_lowest
#print axioms TURN.F_ours
#print axioms TURN.F_smooth
#print axioms TURN.every_kappa
#print axioms TURN.well_always_wins
#print axioms TURN.mu_negative
#print axioms TURN.share
