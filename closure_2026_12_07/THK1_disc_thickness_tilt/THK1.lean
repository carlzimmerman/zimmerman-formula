/- THK1 (thk1.out). Tilt units 1e-3, line 150; rms 1e-4, U 1e-2. decide only. Adopts nothing.
Canonical P3 (thick) tilt +0.220 > 0.150 FAILS (QX8 +0.170); gas-only +0.240. Alt P3 +0.110 <= 0.150 PASSES.
G10a P3: 0.0557 @ 0.58 canonical, 0.0556 @ 0.52 alt pass. KT2 ladder 0.0030 <= 0.005. -/
namespace THK1
theorem g10b_canonical_fails : 220 > 150 ∧ 220 > 170 := by decide
theorem g10b_alt_passes : 110 ≤ 150 := by decide
theorem g10a : 557 ≤ 660 ∧ 50 ≤ 58 ∧ 58 ≤ 80 ∧ 556 ≤ 660 ∧ 50 ≤ 52 ∧ 52 ≤ 80 := by decide
theorem kt2 : 30 ≤ 50 := by decide
end THK1
