# R6W1 RESULT: with rule 6 as worded, scorecard row 17 stays NO POWER / NO POWER; the miss at R2500 stays

2026-12-21. Decision and lines: `../CARLS_DECISION_2026-12-21_RULE_6_WORDING.md` (23d3fe1fec), committed alone before this ran. Adopts nothing, moves no word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical / alt, never pooled. Cold dark energy, never a particle.

| | rule 6 as worded | RNP1's code |
|---|---|---|
| row 17, q at R500 (fails only if the lower bound is above 1), canonical | 0.573 [0.506, 0.624] **NO POWER** | 0.698 [0.593, 0.759] NO POWER |
| same, alt | 0.613 [0.515, 0.667] **NO POWER** | 0.703 [0.637, 0.768] NO POWER |
| measured over predicted mass at R2500 (reported, no word) | **2.10 / 1.97** | 1.57 / 1.52 (FLP1's blind check, its own star share) |

- The gate at R500 only fails when the form predicts too much cold mass. The wording predicts less than the code, so the row moves further from failing and still tests nothing.
- At R2500 the form predicts too little. No scorecard row looks there. With SRJ1's own group gas profile instead of FLP1's gas and stars the factor is 1.97 / 1.79.
- The extra part in the code is zero for systems slower than 265.8 / 288.1 km/s, so no galaxy, dwarf or galaxy-lens row is touched by the choice of reading.

Known answers: RNP1's stored q returns exactly with its own layout; junction continuous to 3e-12; mass at turnaround kept to 2e-16; FLP1's 2.10 / 1.97 reproduced. Expectation NO POWER (90 %): right.
`r6w1.py` runs RNP1's script read only up to its runs and writes nothing there.
