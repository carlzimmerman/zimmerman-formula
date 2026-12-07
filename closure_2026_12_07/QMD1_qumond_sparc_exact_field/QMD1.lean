/- QMD1 (qmd1.out). Units: rms 1e-4, U 1e-2, tilt 1e-3. decide only. Adopts nothing.
Canonical: QUMOND S 0.0562 @ U 0.58 passes G10a; tilt +0.180 > 0.150 fails G10b (AQUAL +0.170, same word).
Alt: QUMOND S 0.0560 @ U 0.52 passes; tilt +0.090 <= 0.150 passes (AQUAL +0.090).
Controls: KQ4 ladder 0.0039 <= 0.005 (units 1e-4: 39 <= 50); KQ3 Kuzmin 0.0053 <= 0.02 (53 <= 200). -/
namespace QMD1
theorem g10a_canonical : 562 ≤ 660 ∧ 50 ≤ 58 ∧ 58 ≤ 80 := by decide
theorem g10b_canonical_fails : 180 > 150 := by decide
theorem g10a_alt : 560 ≤ 660 ∧ 50 ≤ 52 ∧ 52 ≤ 80 := by decide
theorem g10b_alt_passes : 90 ≤ 150 := by decide
theorem controls : 39 ≤ 50 ∧ 53 ≤ 200 := by decide
end QMD1
