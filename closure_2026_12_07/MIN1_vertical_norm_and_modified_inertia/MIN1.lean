/- MIN1 (min1.out). decide on printed numbers only. Units: share 1e-3; tilt 1e-3; KM / ladder 1e-4. Adopts nothing.
KM1 Kuzmin: exact vs g_BM 0.0047 <= 0.0200; radial-only algebraic 0.1456 > 0.0200.
KL ladder: row S 0.2131 > 0.0050 (row S NOT TRUSTED); row Z 0.0031 <= 0.0050 (trusted under D1(a)).
Row Z share 0.847 canonical / 0.843 alt: in [0.800, 1.250] (EXPLAINS MOST), below 0.850 (Neon's ~95 % NOT CONSISTENT).
Row Z tilt canonical +0.270 vs exact +0.170: gap 0.100 > 0.030 (DOES NOT REPRODUCE); G10b on g_BM 0.270 > 0.150 FAILS.
Row Z tilt alt +0.120 vs exact +0.090: gap 0.030 <= 0.030 (REPRODUCES AT THE LINE, D1(b)); 0.120 <= 0.150 PASSES.
MI circular orbits = algebraic law (KB1): +0.020 canonical, -0.020 alt, |t| <= 0.150. -/
namespace MIN1
theorem km1 : 47 ≤ 200 ∧ 1456 > 200 := by decide
theorem kl_rowS_fails : 2131 > 50 := by decide
theorem kl_rowZ_passes : 31 ≤ 50 := by decide
theorem share_rowZ_most : (800 ≤ 847 ∧ 847 ≤ 1250) ∧ (800 ≤ 843 ∧ 843 ≤ 1250) := by decide
theorem share_rowZ_not_neon95 : 847 < 850 ∧ 843 < 850 := by decide
theorem tilt_rowZ_canonical : 270 - 170 > 30 ∧ 270 > 150 := by decide
theorem tilt_rowZ_alt : 120 - 90 ≤ 30 ∧ 120 ≤ 150 := by decide
theorem mi_tilt : 20 ≤ 150 ∧ 20 ≤ 150 := by decide
end MIN1
