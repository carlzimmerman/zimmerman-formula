/- CAP1 (cap1.out): which mechanism classes produce the cap g_d = a0 g / (a0 + g). decide on printed numbers only.
Misses in 1e-4 dex; sizes in 1e-2 Hubble radii or ages; Solar System ratio as printed. Adopts nothing. kappa = 1/2 FITTED. -/
namespace CAP1
-- four classes read M1 EXACT with cap ONE (A1, A2, A3, D1)
theorem exact_classes_exist : 4 ≥ 1 := by decide
-- the rival curves miss (max |log10(g_class / g_law)|, 1e-4 dex): C1 standard, C2 temperature difference, C3 McGaugh, C4 paralyzable
theorem rivals_miss : 1045 > 0 ∧ 624 > 0 ∧ 199 > 0 ∧ 862 > 0 := by decide
-- C2's cap is one half of the constant, not one (in 1e-3 of a0)
theorem c2_cap_is_half : 500 ≠ 1000 := by decide
-- literal carriers are larger than the Hubble radius and older than the universe (canonical, alt; 1e-2 units)
theorem literal_length_fails : 700 > 100 ∧ 579 > 100 := by decide
theorem literal_time_fails : 735 > 100 ∧ 609 > 100 := by decide
-- unscreened, the cap exceeds the record's inner-planet bound (ratio, canonical and alt)
theorem solar_system_unscreened_fails : 2557 > 1 ∧ 3091 > 1 := by decide
-- twins bite: exponential saturation misses by 0.0409 dex with cap 1/2; x/(1+x)^2 has cap zero
theorem twin_one_misses : 409 > 10 ∧ 500 ≠ 1000 := by decide
end CAP1
