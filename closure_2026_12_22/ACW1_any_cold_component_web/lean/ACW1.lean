import Mathlib

/-!
# ACW1: a bound that holds for every cold component

Information only; adopts nothing.

What is certified. Space is replaced by finitely many cells `i`. `F i` is what light sees of ordinary matter and the law together, `C i` the
density of the cold component. Row `A k` turns a map into one wave (cosine or sine part) `k`; `w b k >= 0` is the share of wave `k` in bin `b`,
so `power w A F C b` is light's power in bin `b`. `h b` is any function with slope `d b >= 0` at the power found, lying above its tangent there
(a convex rising penalty). Then for ANY map `C`, itself allowed or not, and EVERY map `C'` that is nowhere below zero and has total `S`,
the summed penalty of `C'` is at least that of `C` minus the gap `sum g C - m S`, `m` being any number below every `g i` (`every_cold`).
The program uses it with `C` = the light map it solved for minus `F`, which need not be allowed; its own allowed map only says how near the bound is.
`smaller_total`: a cold component with a smaller total is contained, if the penalty does not see a constant.

What is not certified: that the program's numbers meet the assumptions (it checks the gap itself, in rounded arithmetic), the boxes, the law,
the shear data. Lean checks that the conclusion follows from the assumptions, not the assumptions.
-/

namespace ACW1
open Finset

variable {ι κ β : Type*} [Fintype ι] [Fintype κ] [Fintype β]

/-- one wave of light's map -/
def wave (A : κ → ι → ℝ) (F C : ι → ℝ) (k : κ) : ℝ := ∑ i, A k i * (F i + C i)

/-- light's power in bin `b` -/
def power (w : β → κ → ℝ) (A : κ → ι → ℝ) (F C : ι → ℝ) (b : β) : ℝ := ∑ k, w b k * wave A F C k ^ 2

/-- slope of the summed penalty with respect to the cold density in cell `i` -/
def slope (w : β → κ → ℝ) (A : κ → ι → ℝ) (F C : ι → ℝ) (d : β → ℝ) (i : ι) : ℝ :=
  ∑ b, d b * ∑ k, w b k * (2 * wave A F C k * A k i)

/-- the heart: a function above its tangent plane at `C` is bounded below on all maps that are nowhere negative and share one total -/
theorem certificate (J : (ι → ℝ) → ℝ) (g C C' : ι → ℝ) (m S : ℝ)
    (tangent : J C' ≥ J C + ∑ i, g i * (C' i - C i)) (low : ∀ i, m ≤ g i) (pos : ∀ i, 0 ≤ C' i) (tot : ∑ i, C' i = S) :
    J C' ≥ J C - (∑ i, g i * C i - m * S) := by
  have h1 : m * S ≤ ∑ i, g i * C' i := by
    rw [← tot, mul_sum]; exact sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (low i) (pos i)
  have h2 : ∑ i, g i * (C' i - C i) = ∑ i, g i * C' i - ∑ i, g i * C i := by
    rw [← sum_sub_distrib]; exact sum_congr rfl fun i _ => by ring
  linarith

lemma wave_sub (A : κ → ι → ℝ) (F C C' : ι → ℝ) (k : κ) :
    wave A F C' k - wave A F C k = ∑ i, A k i * (C' i - C i) := by
  unfold wave; rw [← sum_sub_distrib]; exact sum_congr rfl fun i _ => by ring

/-- power is a sum of squares, so it lies above its tangent plane -/
theorem power_tangent (w : β → κ → ℝ) (hw : ∀ b k, 0 ≤ w b k) (A : κ → ι → ℝ) (F C C' : ι → ℝ) (b : β) :
    power w A F C b + ∑ k, w b k * (2 * wave A F C k * (wave A F C' k - wave A F C k)) ≤ power w A F C' b := by
  unfold power; rw [← sum_add_distrib]
  refine sum_le_sum fun k _ => ?_
  have := mul_nonneg (hw b k) (sq_nonneg (wave A F C' k - wave A F C k)); nlinarith

lemma slope_sum (w : β → κ → ℝ) (A : κ → ι → ℝ) (F C C' : ι → ℝ) (d : β → ℝ) :
    ∑ i, slope w A F C d i * (C' i - C i)
      = ∑ b, d b * ∑ k, w b k * (2 * wave A F C k * (wave A F C' k - wave A F C k)) := by
  simp only [slope, wave_sub, sum_mul, mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun b _ => ?_
  rw [sum_comm]
  exact sum_congr rfl fun k _ => sum_congr rfl fun i _ => by ring

/-- the bound of the lane: it holds for EVERY cold component -/
theorem every_cold (w : β → κ → ℝ) (hw : ∀ b k, 0 ≤ w b k) (A : κ → ι → ℝ) (F C : ι → ℝ) (h : β → ℝ → ℝ) (d : β → ℝ)
    (hd : ∀ b, 0 ≤ d b) (conv : ∀ b y, h b (power w A F C b) + d b * (y - power w A F C b) ≤ h b y) (m S : ℝ)
    (low : ∀ i, m ≤ slope w A F C d i) (C' : ι → ℝ) (pos : ∀ i, 0 ≤ C' i) (tot : ∑ i, C' i = S) :
    ∑ b, h b (power w A F C' b) ≥ ∑ b, h b (power w A F C b) - (∑ i, slope w A F C d i * C i - m * S) := by
  refine certificate (fun X => ∑ b, h b (power w A F X b)) (slope w A F C d) C C' m S ?_ low pos tot
  show _ ≥ _
  rw [slope_sum, ← sum_add_distrib]
  refine sum_le_sum fun b _ => le_trans ?_ (conv b (power w A F C' b))
  have := mul_le_mul_of_nonneg_left (power_tangent w hw A F C C' b) (hd b)
  nlinarith

/-- a smaller total is contained: lift the map by a constant, which the penalty does not see -/
theorem smaller_total [Nonempty ι] (J : (ι → ℝ) → ℝ) (blind : ∀ C (x : ℝ), J (fun i => C i + x) = J C) (C' : ι → ℝ) (S : ℝ)
    (pos : ∀ i, 0 ≤ C' i) (tot : ∑ i, C' i ≤ S) : ∃ C'' : ι → ℝ, (∀ i, 0 ≤ C'' i) ∧ ∑ i, C'' i = S ∧ J C'' = J C' := by
  have n : (0 : ℝ) < Fintype.card ι := by exact_mod_cast Fintype.card_pos
  refine ⟨fun i => C' i + (S - ∑ i, C' i) / Fintype.card ι, fun i => ?_, ?_, blind _ _⟩
  · have := div_nonneg (sub_nonneg.2 tot) n.le; have := pos i; positivity
  · rw [sum_add_distrib, sum_const, card_univ, nsmul_eq_mul]; field_simp; ring

/-- the penalty of this lane, `max (R - 1) 0`, lies above its tangent (slope 1 above 1, slope 0 at or below 1) -/
theorem penalty_tangent (x y : ℝ) : max (x - 1) 0 + (if 1 < x then 1 else 0) * (y - x) ≤ max (y - 1) 0 := by
  split_ifs with hx
  · rw [max_eq_left (by linarith)]; linarith [le_max_left (y - 1) 0]
  · rw [max_eq_right (by linarith)]; linarith [le_max_right (y - 1) 0]

end ACW1

#print axioms ACW1.certificate
#print axioms ACW1.power_tangent
#print axioms ACW1.every_cold
#print axioms ACW1.smaller_total
#print axioms ACW1.penalty_tangent
