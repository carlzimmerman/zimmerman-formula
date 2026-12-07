/- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
PA16 (pa16.out). decide on printed numbers only. Adopts nothing.
max R(E1) = 0.2008 (x1e4: 2008) < 1 -> NOT VISIBLE, F = 4.98; max R(E2) = 0.05347 (x1e4: 535) < 1.
tau_eye = 1.601e23 s > age 4.35e17 s (units 1e15 s: 160100000 > 435) -> SURVIVES.
Controls: K1 5.01e-4 <= 1e-2 (x1e5: 50 <= 1000); K2 9.85e-4 <= 1e-2 (99 <= 1000); K3 1.41e-9 <= 1e-3. -/
namespace PA16
theorem not_visible_E1 : 2008 < 10000 := by decide
theorem not_visible_E2 : 535 < 10000 := by decide
theorem survives : 160100000 > 435 := by decide
theorem k1 : 50 ≤ 1000 := by decide
theorem k2 : 99 ≤ 1000 := by decide
end PA16
