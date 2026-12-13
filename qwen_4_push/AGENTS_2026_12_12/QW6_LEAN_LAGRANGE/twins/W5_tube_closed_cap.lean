import QW6B4Tube

/-! Twin W5: the tube lemma with a CLOSED cap (`|p| <= 1` instead of `< 1`). The uniform margin
`m > 0` that the proof consumes disappears, and the statement is false (`p = 1`, `dp = 0`). Fails on
content. -/

open Set Filter
open QW6B4

example {X : Type*} [TopologicalSpace X] {p dp : X → ℝ}
    (hp : Continuous p) (hdp : Continuous dp) (hds : HasCompactSupport dp)
    (h : ∀ x, |p x| ≤ 1) : ∃ eps : ℝ, 0 < eps ∧ ∀ t, |t| < eps → ∀ x, |p x + t * dp x| < 1 :=
  tube_exists hp hdp hds h

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
