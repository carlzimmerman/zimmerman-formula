/- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
PA17 Stage 0 (pa17_stage0.out). decide on printed numbers only. Adopts nothing.
max R(E1) in the notch with DESI = 1.183e-3 (x1e5: 118) <= 0.01 (1000) -> CLOSED.
PA16 re-read: max R(E1) = 1.820e-2 (x1e5: 1820) < 1 (100000) -> NOT VISIBLE, F = 54.9. -/
namespace PA17
theorem notch_closed : 118 ≤ 1000 := by decide
theorem pa16_reread_not_visible : 1820 < 100000 := by decide
end PA17
