/- ARM3 (criteria 486d633d0c). decide on printed numbers only (x 1000). Adopts nothing. -/
namespace ARM3
-- forecast sigma_s at 0.11 dex, primary inputs, against 350
theorem A_canonical_unpowered : 1002 > 350 := by decide
theorem A_alt_unpowered : 829 > 350 := by decide
theorem B_canonical_unpowered : 803 > 350 := by decide
theorem B_alt_unpowered : 666 > 350 := by decide
-- K3 on B fails: law-made counts give s = +0.709 (not within 0.3 of -1); halo-made +1.715 (not within 0.3 of 0)
theorem k3_law_fails : 709 + 1000 > 300 := by decide
theorem k3_halo_fails : 1715 > 300 := by decide
end ARM3
