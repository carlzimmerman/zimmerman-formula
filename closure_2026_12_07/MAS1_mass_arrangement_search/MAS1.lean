/- MAS1 (mas1.out frozen; mas1_d1.out D1 POST RESULT). decide on printed numbers only, scaled x1000. Adopts nothing.
Frozen controls: K1 0.11362 > 0.02 (FAIL), K3 E0 0.0492 > 0.03 (FAIL) -> frozen words GRADER FAILED.
D1 ladders: E0 D1b 0.0163, D1c 0.0027; E1 canonical 0.0158 / 0.0122; E1 alt 0.0195 / 0.0080 (line 0.030).
Words via D1: A_max 1.775 (E0), 1.733 (E1 canonical), 1.841 (E1 alt) <= 2 -> CAPPED AT ORDER a0. -/
namespace MAS1
theorem frozen_k1_fails : 11362 > 2000 := by decide
theorem frozen_k3_fails : 492 > 300 := by decide
theorem d1_e0_ladders : 163 ≤ 300 ∧ 27 ≤ 300 := by decide
theorem d1_e1c_ladders : 158 ≤ 300 ∧ 122 ≤ 300 := by decide
theorem d1_e1a_ladders : 195 ≤ 300 ∧ 80 ≤ 300 := by decide
theorem e0_capped : 1775 ≤ 2000 := by decide
theorem e1_canonical_capped : 1733 ≤ 2000 := by decide
theorem e1_alt_capped : 1841 ≤ 2000 := by decide
theorem above_lone_mass_bound : 1775 > 1000 := by decide
end MAS1
