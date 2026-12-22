/-
NWT7: a capped cold component beside a law that reads baryons only (CANDIDATES.md). What is exact.
law M k = M/2 + sqrt(M^2/4 + M k), k = a0 r^2 / G > 0: the mass the law shows for the mass M it reads. Cap: the cold mass inside r is
min (D r) (s r^3), D the uncapped profile, s = 4 pi rho_w / 3. Lean certifies that conclusions follow from these definitions, nothing about nature.
Build: ./compile.sh
-/
import Mathlib

namespace NWT7

noncomputable def law (M k : ℝ) : ℝ := M / 2 + Real.sqrt (M ^ 2 / 4 + M * k)
/-- read once: the law sees the baryons `b`, the cold mass is added -/
noncomputable def once (b c k : ℝ) : ℝ := law b k + c
/-- read twice (NWT4): the law sees baryons plus cold -/
noncomputable def twice (b c k : ℝ) : ℝ := law (b + c) k
noncomputable def cap (D : ℝ → ℝ) (s r : ℝ) : ℝ := min (D r) (s * r ^ 3)

/-- capping never raises the pull -/
theorem cap_le (D : ℝ → ℝ) (s r b k : ℝ) : once b (cap D s r) k ≤ once b (D r) k := by
  unfold once cap; have := min_le_left (D r) (s * r ^ 3); linarith

/-- strictly lower exactly where the uncapped profile holds more than the wall allows -/
theorem cap_lt_iff (D : ℝ → ℝ) (s r b k : ℝ) : once b (cap D s r) k < once b (D r) k ↔ s * r ^ 3 < D r := by
  unfold once cap
  constructor
  · intro h; by_contra hn; rw [min_eq_left (not_lt.mp hn)] at h; exact lt_irrefl _ h
  · intro h; rw [min_eq_right h.le]; linarith

/-- if the mean density inside r falls outward, one wall radius divides the system: outside it nothing changes -/
theorem unchanged_outside {D : ℝ → ℝ} {s rw r b k : ℝ} (hr : 0 < rw) (hle : rw ≤ r)
    (hmean : D r / r ^ 3 ≤ D rw / rw ^ 3) (hw : D rw = s * rw ^ 3) : once b (cap D s r) k = once b (D r) k := by
  have hrw : 0 < rw ^ 3 := by positivity
  have hr3 : 0 < r ^ 3 := by have := lt_of_lt_of_le hr hle; positivity
  have h1 : D rw / rw ^ 3 = s := by rw [hw, mul_div_assoc, div_self hrw.ne', mul_one]
  rw [h1, div_le_iff₀ hr3] at hmean
  unfold once cap; rw [min_eq_left hmean]

/-- and inside it the pull is that of the wall density, not above the uncapped one -/
theorem wall_inside {D : ℝ → ℝ} {s rw r b k : ℝ} (hr : 0 < r) (hle : r ≤ rw)
    (hmean : D rw / rw ^ 3 ≤ D r / r ^ 3) (hw : D rw = s * rw ^ 3) : once b (cap D s r) k = once b (s * r ^ 3) k := by
  have hrw : 0 < rw ^ 3 := by have := lt_of_lt_of_le hr hle; positivity
  have hr3 : 0 < r ^ 3 := by positivity
  have h1 : D rw / rw ^ 3 = s := by rw [hw, mul_div_assoc, div_self hrw.ne', mul_one]
  rw [h1, le_div_iff₀ hr3] at hmean
  unfold once cap; rw [min_eq_right hmean]

/-- reading the cold mass a second time always costs extra pull -/
theorem twice_gt_once {b c k : ℝ} (hb : 0 < b) (hc : 0 < c) (hk : 0 < k) : once b c k < twice b c k := by
  unfold once twice law
  set u := Real.sqrt (b ^ 2 / 4 + b * k) with hu
  have hu2 : u ^ 2 = b ^ 2 / 4 + b * k := Real.sq_sqrt (by positivity)
  have hu0 : 0 ≤ u := Real.sqrt_nonneg _
  have hub : u < b / 2 + k := by
    by_contra h; have h := not_lt.mp h
    have : (b / 2 + k) ^ 2 ≤ u ^ 2 := by apply pow_le_pow_left₀ (by positivity) h
    nlinarith [sq_pos_of_pos hk]
  have : u + c / 2 < Real.sqrt ((b + c) ^ 2 / 4 + (b + c) * k) := by
    apply Real.lt_sqrt_of_sq_lt
    nlinarith
  linarith

/-- the ceiling: where the mean dynamical density is d (in the wall's units), the capped cold part is at most the share w / d -/
theorem ceiling {D : ℝ → ℝ} {w d v r : ℝ} (hd : 0 < d) (hv : 0 < v) (hr : 0 < r) :
    cap D (v * w) r / (v * d * r ^ 3) ≤ w / d := by
  have h : cap D (v * w) r ≤ v * w * r ^ 3 := min_le_right _ _
  have h3 : 0 < v * d * r ^ 3 := by positivity
  rw [div_le_div_iff₀ h3 hd]
  nlinarith [mul_le_mul_of_nonneg_right h hd.le]

/-- a phase-space wall Q sigma^3 with one Q: the walls of two systems differ by the cube of the speed ratio -/
theorem phase_walls {Q a b : ℝ} (hQ : 0 < Q) (hb : 0 < b) : (Q * a ^ 3) / (Q * b ^ 3) = (a / b) ^ 3 := by
  field_simp

/-- the cosmic mean n0 (1+z)^3 exceeds any fixed wall w once (1+z)^3 > w / n0: a constant wall is not dust-like early -/
theorem mean_crosses {n0 w x : ℝ} (hn : 0 < n0) (h : w / n0 < x ^ 3) : w < n0 * x ^ 3 := by
  rw [div_lt_iff₀ hn] at h; linarith

end NWT7

#print axioms NWT7.cap_le
#print axioms NWT7.cap_lt_iff
#print axioms NWT7.unchanged_outside
#print axioms NWT7.wall_inside
#print axioms NWT7.twice_gt_once
#print axioms NWT7.ceiling
#print axioms NWT7.phase_walls
#print axioms NWT7.mean_crosses
