/- OWH10, the exact parts of the note on the lowest state (LOWEST_STATE.md).
   Lean checks these sums, not the reading: B is set by hand; nothing here is evidence for the rule.
   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled. -/
import Mathlib

open Real

namespace OWH10

/-- The volume a round halo of calm charge `N` holds above the strength `g`: `(4 pi/3) (G N/g)^(3/2)`. -/
noncomputable def vol (G g N : ℝ) : ℝ := 4 * π / 3 * ((G * N / g) * √(G * N / g))

/-- Two halos far apart hold less than one round halo with all their charge. -/
theorem two_hold_less {G g a b : ℝ} (hG : 0 < G) (hg : 0 < g) (ha : 0 < a) (hb : 0 < b) :
    vol G g a + vol G g b < vol G g (a + b) := by
  have h : G * (a + b) / g = G * a / g + G * b / g := by ring
  have hx : 0 < G * a / g := by positivity
  have hy : 0 < G * b / g := by positivity
  unfold vol
  rw [h]
  have h1 : √(G * a / g) < √(G * a / g + G * b / g) := Real.sqrt_lt_sqrt hx.le (by linarith)
  have h2 : √(G * b / g) < √(G * a / g + G * b / g) := Real.sqrt_lt_sqrt hy.le (by linarith)
  have h3 := mul_lt_mul_of_pos_left h1 hx
  have h4 := mul_lt_mul_of_pos_left h2 hy
  have hp : 0 < 4 * π / 3 := by positivity
  nlinarith [mul_lt_mul_of_pos_left (add_lt_add h3 h4) hp]

/-- The three second-order terms of a ripple of order `l` sum up to `-(3/8)(l+1)(l-1)(2l+1)`. -/
noncomputable def ripple (l : ℝ) : ℝ := -(3 / 4) * l * (l + 1) ^ 2 + 3 / 4 * (l * (l + 1)) + 3 / 8 * (l + 1) ^ 2

theorem ripple_eq (l : ℝ) : ripple l = -(3 / 8) * ((l + 1) * (l - 1) * (2 * l + 1)) := by
  unfold ripple; ring

/-- Order 1 is a shift of the whole halo and costs nothing. -/
theorem shift_costs_nothing : ripple 1 = 0 := by rw [ripple_eq]; norm_num

/-- Every order from 2 on loses volume, so a round halo gains by no small change of shape. -/
theorem every_ripple_loses (l : ℕ) (hl : 2 ≤ l) : ripple l < 0 := by
  rw [ripple_eq]
  have h : (2 : ℝ) ≤ l := by exact_mod_cast hl
  have : 0 < ((l : ℝ) + 1) * (l - 1) * (2 * l + 1) := by
    apply mul_pos (mul_pos _ _) <;> linarith
  linarith

/-- If for every depth `s` the volume is at most `4 pi G N s/g^2` (flux, places less deep than `s`) plus
`(4 pi/3)(G N/s)^3` (capacity, places deeper than `s`), it is at most four times the round halo's. -/
theorem never_more_than_four {G g N V : ℝ} (hG : 0 < G) (hg : 0 < g) (hN : 0 < N)
    (h : ∀ s > 0, V ≤ 4 * π * (G * N) * s / g ^ 2 + 4 * π / 3 * (G * N / s) ^ 3) :
    V ≤ 4 * vol G g N := by
  set q := √(G * N / g) with hq
  have hx : 0 < G * N / g := by positivity
  have hq0 : 0 < q := Real.sqrt_pos.mpr hx
  have hq2 : q ^ 2 = G * N / g := Real.sq_sqrt hx.le
  have hM : G * N = g * q ^ 2 := by rw [hq2]; field_simp
  have h1 := h (g * q) (by positivity)
  have e : 4 * π * (G * N) * (g * q) / g ^ 2 + 4 * π / 3 * (G * N / (g * q)) ^ 3 = 4 * vol G g N := by
    unfold vol
    rw [← hq, ← hq2, hM]
    field_simp
    ring
  linarith

end OWH10

#print axioms OWH10.two_hold_less
#print axioms OWH10.every_ripple_loses
#print axioms OWH10.shift_costs_nothing
#print axioms OWH10.never_more_than_four
