/-
FMZ1: the arithmetic behind FCR1's test T4 as graded.
The calibrations' printed examples; the word with fewer than five galaxies; the median of the three
measured offsets (-0.216, -0.186, -0.117 dex, as fmz1.out prints them) is the middle one and lies above
the line of -0.20; and a shift of every offset by s keeps their order and moves the median by exactly s (the sabotage S1).
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/
import Mathlib

namespace FMZ1

/-- Pettini & Pagel 2004, N2 and O3N2 -/
def ohN2 (n2 : ℚ) : ℚ := 89/10 + 57/100 * n2
def ohO3N2 (x : ℚ) : ℚ := 873/100 - 32/100 * x

theorem k2_n2 : ohN2 (-1) = 833/100 := by unfold ohN2; norm_num
theorem k2_o3n2 : ohO3N2 1 = 841/100 := by unfold ohO3N2; norm_num

/-- the page's words, as a function of N, the median and the interval -/
inductive Word | holds | fails | refuted | cannot
  deriving DecidableEq

def word (n : ℕ) (med lo hi : ℚ) : Word :=
  if n < 5 then Word.cannot
  else if med ≤ -1/5 ∧ hi < 0 then Word.holds
  else if -1/5 < lo then (if 0 ≤ med then Word.refuted else Word.fails)
  else Word.cannot

/-- with fewer than five galaxies the word is CANNOT TELL, whatever the numbers -/
theorem few_cannot (n : ℕ) (h : n < 5) (med lo hi : ℚ) : word n med lo hi = Word.cannot := by
  unfold word; simp [h]

/-- the three offsets are ordered, so the median is the middle one, -0.186 -/
theorem ordered : (-216/1000 : ℚ) < -186/1000 ∧ (-186/1000 : ℚ) < -117/1000 := by norm_num

/-- the measured median does not reach the line of -0.20 -/
theorem measured_short : (-1/5 : ℚ) < -186/1000 := by norm_num

/-- but every one lies below the relation -/
theorem all_below : (-216/1000 : ℚ) < 0 ∧ (-186/1000 : ℚ) < 0 ∧ (-117/1000 : ℚ) < 0 := by norm_num

/-- the sabotage keeps the order of any three offsets, so the middle stays the middle, shifted by s -/
theorem shift_keeps_order (a b c s : ℚ) (h1 : a ≤ b) (h2 : b ≤ c) : a + s ≤ b + s ∧ b + s ≤ c + s := by
  constructor <;> linarith

/-- with s = 0.3 the median goes above the relation -/
theorem sabotaged_above : (0 : ℚ) < -186/1000 + 3/10 := by norm_num

end FMZ1
