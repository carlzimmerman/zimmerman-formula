import Mathlib

/-!
# SYN11A: exact statements behind T2 and T9
Lean certifies that the conclusions follow from the premises, not the premises.
-/

namespace SYN11A

/-- On the uniform universe the leftover form in the shift of `eta` is at most `-1/8` of the density, for every wave (`x = 4k²/(3ρ)`), even without a range term. -/
theorem universe_form (x : ℝ) (hx : 0 ≤ x) : 3 * x / (2 * (1 + x) ^ 2) - 1 / 2 ≤ -(1 / 8) := by
  have h : 0 < 2 * (1 + x) ^ 2 := by positivity
  have h2 : 3 * x / (2 * (1 + x) ^ 2) ≤ 3 / 8 := by
    rw [div_le_iff₀ h]; nlinarith [sq_nonneg (x - 1)]
  linarith

/-- With the momentum trace fixed, the stiffness of `eta` is positive exactly while `n(n+1)/2 · e η² < 2/3` (`s = e η²`). -/
theorem stiffness_sign (n s : ℝ) (hn : 1 ≤ n) (hs : 0 ≤ s) :
    0 < 1 - 2 * n ^ 2 * s / (4 / 3 + n * (n - 1) * s) ↔ n * (n + 1) / 2 * s < 2 / 3 := by
  have h1 : 0 ≤ n * (n - 1) * s := mul_nonneg (mul_nonneg (by linarith) (by linarith)) hs
  have h : 0 < 4 / 3 + n * (n - 1) * s := by linarith
  rw [sub_pos, div_lt_one h]
  constructor <;> intro H <;> nlinarith

/-- One static solution: if the pairing of the two differences is not positive while the restoring term rises strictly, the two solutions agree at every point. -/
theorem one_solution {m : ℕ} (T : ℝ → ℝ) (hT : StrictMono T) (a b w : Fin m → ℝ) (hw : ∀ i, 0 < w i)
    (h : ∑ i, w i * ((a i - b i) * (T (a i) - T (b i))) ≤ 0) : a = b := by
  have hp : ∀ i, 0 ≤ (a i - b i) * (T (a i) - T (b i)) := by
    intro i
    rcases le_total (a i) (b i) with q | q
    · exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith [hT.monotone q])
    · exact mul_nonneg (by linarith) (by linarith [hT.monotone q])
  have h0 : ∑ i, w i * ((a i - b i) * (T (a i) - T (b i))) = 0 :=
    le_antisymm h (Finset.sum_nonneg fun i _ => mul_nonneg (hw i).le (hp i))
  funext i
  have hi := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => mul_nonneg (hw i).le (hp i))).mp h0 i (Finset.mem_univ i)
  rcases mul_eq_zero.mp hi with q | q
  · exact absurd q (hw i).ne'
  · rcases mul_eq_zero.mp q with r | r
    · linarith
    · exact hT.injective (by linarith)

/-- The twin's altered first statement is false. -/
theorem m1_false : ¬ ∀ x : ℝ, 0 ≤ x → 3 * x / (2 * (1 + x) ^ 2) - 1 / 2 ≤ -(1 / 4) := by
  intro h; have := h 1 (by norm_num); norm_num at this

/-- The twin's altered second statement is false. -/
theorem m2_false : ¬ ∀ n s : ℝ, 1 ≤ n → 0 ≤ s → (0 < 1 - 2 * n ^ 2 * s / (4 / 3 + n * (n - 1) * s) ↔ n * (n + 1) / 2 * s < 1) := by
  intro h; have := (h 1 (4 / 5) (by norm_num) (by norm_num)).mpr (by norm_num); norm_num at this

end SYN11A

#print axioms SYN11A.universe_form
#print axioms SYN11A.stiffness_sign
#print axioms SYN11A.one_solution
#print axioms SYN11A.m1_false
#print axioms SYN11A.m2_false
