-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/- PA10 MUTATED copy (86.3 -> 99.3); must fail. PA10 certificate: trust-check arithmetic from pa10_A.out / cache (rounded toward the failing side where it matters). Adopts nothing. -/
import Mathlib
-- T2: best solved share 86.2 % below 99 %
theorem t2_fails : (99.3 : ℝ) < 99 := by norm_num
-- T3: |deconvolved - injected| within 0.03 at 0.10, 0.20, 0.30
theorem t3 : |(0.1206 : ℝ) - 0.1055| ≤ 0.03 ∧ |(0.2056 : ℝ) - 0.1919| ≤ 0.03 ∧ |(0.2772 : ℝ) - 0.2805| ≤ 0.03 := by
  refine ⟨?_, ?_, ?_⟩ <;> rw [abs_le] <;> constructor <;> norm_num
-- T4 passes the gate; T5 planted fail still passes it (so T5 fails)
theorem t4_t5 : (0.0190 : ℝ) ≤ 0.0660 ∧ (0.0522 : ℝ) ≤ 0.0660 ∧ (0.50 : ℝ) ≤ 0.74 ∧ (0.74 : ℝ) ≤ 0.80 := by norm_num
-- T6: cross section x 10 moves rms by under 5 %; the other two by more
theorem t6 : |(0.0964 : ℝ) / 0.0967 - 1| < 0.05 ∧ (1.05 : ℝ) ≤ 0.1496 / 0.0967 ∧ (1.05 : ℝ) ≤ 0.1329 / 0.0967 := by
  refine ⟨?_, ?_, ?_⟩ <;> [rw [abs_lt]; skip; skip] <;> norm_num
-- information: lowest DS zero-scatter rms above the line; form B half A below it
theorem info : (0.0660 : ℝ) < 0.0904 ∧ (0.0508 : ℝ) ≤ 0.0660 ∧ (0.0517 : ℝ) ≤ 0.0660 := by norm_num
