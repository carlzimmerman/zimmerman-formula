/- ARM2 (criteria 0aa383653b). decide on printed numbers only (x 1000). Adopts nothing. -/
namespace ARM2
-- K2 synthetic recovery fails: law case s = -0.040 misses -1 by > 0.3; halo case s = +1.456 misses 0 by > 0.3
theorem k2_law_case_fails : 1000 - 40 > 300 := by decide
theorem k2_halo_case_fails : 1456 > 300 := by decide
-- stage 1: forecast sigma_s 0.856 / 0.857 > 0.35 on both footings
theorem unpowered_canonical : 856 > 350 := by decide
theorem unpowered_alt : 857 > 350 := by decide
theorem k3_enough : 137 ≥ 60 := by decide
-- information: beta's interval spans 0 (primary canonical: -0.567 .. +0.329)
theorem info_beta_spans_zero : 567 > 0 ∧ 329 > 0 := by decide
end ARM2
