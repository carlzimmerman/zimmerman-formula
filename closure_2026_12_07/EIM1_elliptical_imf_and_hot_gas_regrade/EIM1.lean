/- EIM1 (eim1.out): QX18's elliptical row re-graded with measured IMF and B18 hot gas. decide on printed numbers only.
Units: D in 1e-4 dex; line 0.15 dex = 1500. Adopts nothing. kappa = 1/2 FITTED.
K0: Kroupa D +0.2099 / +0.1888 reproduced (> line: QX18's FAIL); Salpeter +0.0711 / +0.0528.
Graded: G+gas +0.0547 / +0.0365, C+gas +0.1105 / +0.0913 (all <= 1500).
MUTATE gas-subtracted on G+gas: dD 0.0666 / 0.0653 < row err 0.091 / 0.089 (does not bite) -> NOT EVALUABLE;
on C+gas it bites by label (0.1105 PASS -> 0.1834 FAIL; alt 0.0913 -> 0.1628).
Outward growth D(8Re)-D(2Re) on graded rows: +0.250 / +0.241 canonical, +0.234 / +0.224 alt (> 0). -/
namespace EIM1
theorem k0_kroupa_canonical_fails_line : 2099 > 1500 := by decide
theorem k0_kroupa_alt_fails_line : 1888 > 1500 := by decide
theorem k0_salpeter_both_pass : 711 ≤ 1500 ∧ 528 ≤ 1500 := by decide
theorem g_gas_canonical_below_line : 547 ≤ 1500 := by decide
theorem c_gas_canonical_below_line : 1105 ≤ 1500 := by decide
theorem g_gas_alt_below_line : 365 ≤ 1500 := by decide
theorem c_gas_alt_below_line : 913 ≤ 1500 := by decide
theorem mutate_gas_g_no_bite_canonical : 666 < 910 := by decide
theorem mutate_gas_g_no_bite_alt : 653 < 890 := by decide
theorem mutate_gas_c_bites_by_label : (1105 ≤ 1500 ∧ 1834 > 1500) ∧ (913 ≤ 1500 ∧ 1628 > 1500) := by decide
theorem mutate_inv_alpha_bites : 2189 > 910 ∧ 1135 > 810 ∧ 2145 > 890 ∧ 1113 > 800 := by decide
theorem own_measurements_enough : 4 ≥ 4 := by decide
theorem growth_remains : 2500 > 0 ∧ 2410 > 0 ∧ 2340 > 0 ∧ 2240 > 0 := by decide
end EIM1
