/- O6C1 MUTATE: planted false claim "D1's converged all-space self-force reaches the 0.01 line" (canonical,
|R_inf| + sigma = 32 + 208 >= 10000, units 1e-6). Must fail. -/
namespace O6C1_MUTATE
theorem d1_reaches_line : 32 + 208 ≥ 10000 := by decide
end O6C1_MUTATE
