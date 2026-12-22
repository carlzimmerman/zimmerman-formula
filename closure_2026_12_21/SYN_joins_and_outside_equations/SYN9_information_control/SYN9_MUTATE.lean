import Mathlib
/-! Twin: the quarters would meet at d = 4. Must fail. -/
theorem quarters_meet_twin (d : ℕ) (hd : 2 ≤ d) : d + 1 = 2 * (d - 1) ↔ d = 4 := by omega
