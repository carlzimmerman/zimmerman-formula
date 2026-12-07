/- LPF1 (canonical, half A, algebraic law; lpf1.out). Units 1e-4 for rms, 1e-2 for U. decide only. Adopts nothing.
s = 2: rms 0.0677 > line 0.0660 and median U 0.31 < 0.50 -> PLANTED FAIL CAUGHT (BOTH).
s = 1/2: rms 0.0708 > 0.0660 (U 0.80 in the window) -> PLANTED FAIL CAUGHT (RMS).
s = 1: rms 0.0485 <= 0.0660 and U 0.53 in [0.50, 0.80] -> passes. -/
namespace LPF1
theorem s2_caught : 677 > 660 ∧ 31 < 50 := by decide
theorem shalf_caught : 708 > 660 := by decide
theorem s1_passes : 485 ≤ 660 ∧ 50 ≤ 53 ∧ 53 ≤ 80 := by decide
end LPF1
