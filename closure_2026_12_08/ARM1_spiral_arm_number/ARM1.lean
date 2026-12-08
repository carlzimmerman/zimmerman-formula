/- ARM1 (criteria 243e2b0e0c). decide on printed numbers only: power P x 1000, hit counts. Adopts nothing. -/
namespace ARM1
theorem k3_enough_galaxies : 23 ≥ 15 := by decide
theorem canonical_unpowered : 176 < 300 := by decide
theorem alt_unpowered : 235 < 300 := by decide
theorem word_unpowered : 176 < 300 ∧ 235 < 300 := by decide
-- information (classes read after the UNPOWERED word): X 1.5 radial hits, law vs halo
theorem info_x15_canonical : 13 > 10 := by decide
theorem info_x2_halo_ahead : 14 > 11 := by decide
end ARM1
