# SHR1 departures (append-only; each entry committed alone before it is used)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (code brought to the frozen text; found after the 1-D grade was first printed), 2026-12-06

FROZEN_CRITERIA.md section 3 freezes the ladder rule with PMIN = 0.6 (observed order at least 0.6; Richardson error
with p clipped to [0.6, 3]). The committed `shr_detect.py` (77265d2ada) still carried the development value
PMIN = 0.75. That is an implementation error against the frozen text, not a change of rule. Change: `shr_detect.PMIN`
set to 0.6, nothing else. The known-answer grade (`kas.py grade`) and every graded word are re-read with the
corrected code, and both readings are reported where they differ. The first print showed one cell where the two
differ: m6 B C(t_end) (rungs 6.345, 6.399, 6.434; observed order 0.616). It reads NOT under 0.75 and converges under
the frozen 0.6. No run is repeated; no other line changes.
