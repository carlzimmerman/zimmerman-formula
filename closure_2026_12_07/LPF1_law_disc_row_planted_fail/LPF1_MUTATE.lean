/- LPF1 MUTATE: claims s = 2 passes the rms line (677 <= 660). Must FAIL. -/
namespace LPF1M
theorem s2_passes : 677 ≤ 660 := by decide
end LPF1M
