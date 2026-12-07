/- MDS1 (mds1_*.out, mds1_P1prime.out). Units 1e-4 dex (per unit z for slopes). decide only. Adopts nothing.
Each gate candidate fails at least (a) and (c); so K2 fails for D1, D2, D12. P1' fails on every sample. -/
namespace MDS1
theorem D1_fails : 1824 > 700 ∧ 6000 - 1453 > 1000 ∧ 3181 > 1000 := by decide        -- (a) t0, (c), (b) |-0.3181|
theorem D2_fails : 821 > 700 ∧ 702 > 700 ∧ 6000 - 2819 > 1000 ∧ 2014 > 1000 := by decide
theorem D12_fails : 1672 > 700 ∧ 906 > 700 ∧ 6000 - 2128 > 1000 ∧ 2633 > 1000 := by decide
theorem D4_info_fails : 1398 > 700 ∧ 6000 - 2712 > 1000 := by decide
theorem mutate_bites : 3306 ≥ 1500 ∧ 3784 ≥ 1500 ∧ 3306 ≥ 1500 := by decide          -- third-0 shifts D1, D2, D12
theorem P1prime_ADS2_fails : 1100 > 500 ∧ 2355 > 500 ∧ 966 > 500 := by decide
end MDS1
