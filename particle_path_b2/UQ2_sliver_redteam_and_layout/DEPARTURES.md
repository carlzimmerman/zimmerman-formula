B2, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-12-05). Nothing here is the framework's theory.

# UQ2 departures from FROZEN_CRITERIA.md (7624127442), append-only, each entry committed alone before it is used

## D1 (known answer KA4: the test radius was set where the next-order term is 1 %)

Seen before writing: the full first run of `uq2.py` (every Part A and Part B number; exit 1 on KA4 and KA6 only).
KA4 asked v^4 = G M a0 within 1 % at r = 100 sqrt(G M / a0). The law g = [g_N + sqrt(g_N^2 + 4 g_N a0)] / 2 gives
g = sqrt(g_N a0) (1 + x/2 + ...) with x = sqrt(g_N / a0) = 1e-2 there, so v^4 / (G M a0) = 1 + x + ... = 1.0100 by
construction (the run printed 1.01005). The known answer was mis-set, not the law. Change: evaluate KA4 at
r = 1000 sqrt(G M / a0), where the same expansion gives 1.001, tolerance unchanged (1 %). No graded number depends on KA4.
