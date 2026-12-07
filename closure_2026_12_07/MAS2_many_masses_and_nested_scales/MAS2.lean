/- MAS2 (criteria 4b64df32cc; D1 8c94178e6b, D2 712365eb99, D3 083b7b20ce; all POST RESULT). decide on printed
   numbers only: A values x1000, D2 gaps and ladders x10000. Adopts nothing. -/
namespace MAS2
theorem frozen_q3_fails : 556 > 30 := by decide
theorem frozen_partA_s1e4_saturates : 1754 ≤ 1761 + 100 := by decide
theorem d1_q3p_case_iii_fails : 39 > 30 := by decide
theorem d1_cutoff_mutant_caught : 514 > 10 := by decide
theorem d2_grid_limited : 425 > 268 ∧ 268 > 64 ∧ 64 ≤ 300 ∧ 5 ≤ 50 := by decide
theorem partA_s1e4_saturates : 1980 ≤ 1968 + 100 := by decide
theorem partA_slog_grows_with_N : 2006 > 1898 + 100 := by decide
theorem partB_mas1best_0p03_grows_per_level : 2445 ≥ 1851 + 100 ∧ 3057 ≥ 2445 + 100 := by decide
theorem partB_mas1best_0p1_grows_per_level : 2369 ≥ 1851 + 100 ∧ 2911 ≥ 2369 + 100 := by decide
theorem partB_pair_0p03_grows_per_level : 1678 ≥ 1346 + 100 ∧ 2009 ≥ 1678 + 100 := by decide
theorem partB_pair_0p1_grows_per_level : 1660 ≥ 1346 + 100 ∧ 1972 ≥ 1660 + 100 := by decide
theorem partB_ring8_0p03_grows_per_level : 2161 ≥ 1592 + 100 ∧ 2729 ≥ 2161 + 100 := by decide
theorem partB_ring8_0p1_grows_per_level : 2130 ≥ 1592 + 100 ∧ 2659 ≥ 2130 + 100 := by decide
theorem d3_mutant_not_caught : 0 ≤ 10 := by decide
theorem overall_modest : 2000 < 3057 ∧ 3057 ≤ 10000 := by decide
end MAS2
