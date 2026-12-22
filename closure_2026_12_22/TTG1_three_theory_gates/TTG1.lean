import Mathlib.Tactic

/-! TTG1. Two short exact statements behind G8. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED.

`red` is the one number that decides stability of the law's field on the expanding universe after the two constraints are solved
(closed form in `ttg1_rest.py universe`, checked there against the 4 x 4 matrix):
  T  = second derivative of the range term, rb, rc = ordinary and cold density, k2 = wave number squared,
  s  = slope of the law times the filter's factor squared, e = 3 (rb + rc) / (4 k2).
Lean proves the inequality from the closed form. It does not prove the closed form, and it says nothing about data. -/

namespace TTG1

noncomputable def e (rb rc k2 : ℝ) : ℝ := 3 * (rb + rc) / (4 * k2)

noncomputable def red (T rb rc k2 s : ℝ) : ℝ :=
  -T - rc + 6 * rc / (1 + e rb rc k2) - 3 * (rb + rc) * (2 + e rb rc k2) / (1 + e rb rc k2) ^ 2 - 4 * k2 / s

/-- the only shape that enters: 3 x / (1 + x)^2 is at most 3/4 -/
theorem shape (x : ℝ) (hx : 0 ≤ x) : 3 * x / (1 + x) ^ 2 ≤ 3 / 4 := by
  have h : 0 < (1 + x) ^ 2 := by positivity
  rw [div_le_iff₀ h]
  nlinarith [sq_nonneg (1 - x)]

/-- H2a: for every wave number, every slope of the law, every filter and any mixture of the two kinds of matter the number is negative,
by at least a quarter of the cold density plus the range term -/
theorem red_neg (T rb rc k2 s : ℝ) (hT : 0 ≤ T) (hb : 0 ≤ rb) (hc : 0 ≤ rc) (hk : 0 < k2) (hs : 0 < s) :
    red T rb rc k2 s ≤ -T - rc / 4 - 4 * k2 / s ∧ red T rb rc k2 s < 0 := by
  have he : 0 ≤ e rb rc k2 := by unfold e; positivity
  have h1 : 0 < 1 + e rb rc k2 := by linarith
  have h2 : 0 < (1 + e rb rc k2) ^ 2 := by positivity
  have hq : 0 < 4 * k2 / s := by positivity
  have hsh := shape (e rb rc k2) he
  have key : -rc + 6 * rc / (1 + e rb rc k2) - 3 * (rb + rc) * (2 + e rb rc k2) / (1 + e rb rc k2) ^ 2 ≤ -rc / 4 := by
    have hsplit : 6 * rc / (1 + e rb rc k2) - 3 * (rb + rc) * (2 + e rb rc k2) / (1 + e rb rc k2) ^ 2
        = rc * (3 * e rb rc k2 / (1 + e rb rc k2) ^ 2) - 3 * rb * (2 + e rb rc k2) / (1 + e rb rc k2) ^ 2 := by
      field_simp
      ring
    have hbar : 0 ≤ 3 * rb * (2 + e rb rc k2) / (1 + e rb rc k2) ^ 2 := by positivity
    have hcold : rc * (3 * e rb rc k2 / (1 + e rb rc k2) ^ 2) ≤ rc * (3 / 4) := mul_le_mul_of_nonneg_left hsh hc
    linarith
  have main : red T rb rc k2 s ≤ -T - rc / 4 - 4 * k2 / s := by
    unfold red
    linarith
  exact ⟨main, by linarith⟩

/-- H2b, second half: whatever negative amount -m the law's own second variation reaches, the matter term 8 k^4 / T makes the sum positive
as soon as m T < 8 k^4. TODAY, at real sizes, the left side is smaller by more than 10^8. T grows as E(z)^n, so in dense, clumpy galaxies
at early times the condition can fail, and it does (ttg1_early.py, ttg1_two.py: two static answers). The statement is a condition, not a clean bill of health. -/
theorem full_operator_pos (T q m k4 : ℝ) (hT : 0 < T) (hq : -m ≤ q) (h : m * T < 8 * k4) : 0 < 8 * k4 / T + q := by
  have : m < 8 * k4 / T := by rwa [lt_div_iff₀ hT]
  linarith

end TTG1

#print axioms TTG1.red_neg
#print axioms TTG1.full_operator_pos
