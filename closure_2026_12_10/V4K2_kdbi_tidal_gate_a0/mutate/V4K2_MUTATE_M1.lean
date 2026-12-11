import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Algebra.BigOperators.Fin

/-! V4K2 MUTATE twin M1 (must FAIL to compile): the point-mass tide sum planted at 9 instead of 6.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. -/

theorem pointmass_sum_M1 (n : Fin 3 → ℝ) (hn : n 0 ^ 2 + n 1 ^ 2 + n 2 ^ 2 = 1) :
    (∑ i : Fin 3, ∑ j : Fin 3, (3 * n i * n j - if i = j then (1 : ℝ) else 0) ^ 2) = 9 := by
  simp only [Fin.sum_univ_three, Fin.isValue]
  simp only [show (0 : Fin 3) ≠ 1 by decide, show (0 : Fin 3) ≠ 2 by decide, show (1 : Fin 3) ≠ 0 by decide,
    show (1 : Fin 3) ≠ 2 by decide, show (2 : Fin 3) ≠ 0 by decide, show (2 : Fin 3) ≠ 1 by decide, ite_true, ite_false]
  linear_combination (9 * (n 0 ^ 2 + n 1 ^ 2 + n 2 ^ 2) + 3) * hn
