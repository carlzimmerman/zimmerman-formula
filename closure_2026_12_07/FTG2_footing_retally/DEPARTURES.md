# FTG2 DEPARTURES (append-only)

Criteria: `FROZEN_CRITERIA.md`, committed alone first (local 622e3a0b2a, origin 5d1cefa5f5).

## D1 (2026-12-07, PRE-RESULT: committed alone before `ftg2.py` exists or has run): K1's target value

Section 4 K1 says the script must reproduce FTG1's used Delta chi2 "-1.679 to 1e-3". That number is a mis-copy: FTG1's
RESULT prints -1.68, and `ftg1.json` (c14ec3e741) holds `dchi_used` = -1.6818881870190927. K1's target is therefore
FTG1's own `ftg1.json` value, -1.68189, to 1e-3, with signs 2 / 2, as the criteria intend ("FTG1 reproduced"). Nothing
else changes. No FTG2 number had been computed when this was written.

## Note N1 (2026-12-07, POST RESULT; not a departure, no number changed): script edits after the first run

After the first `--mutate` / main runs, `ftg2.py` was edited three times; every tally, z, sensitivity and twin count is
unchanged (the reruns are byte-identical in their numbers):
1. In the `--mutate` pass only, K1 compares with FTG1's own mutant (`ftg1_MUTATE.json`, +2.17909) instead of FTG1's main
   value; it reproduces it exactly. The main pass's K1 is as frozen (D1).
2. Block B's tally line says "rescaled per row" instead of "RESCALED", because section 2 rescales B per row.
3. The generated `FTG2.lean` now also certifies the mutant and twin pass marks and the final word (section 3: NO WORD
   if a twin or the mutant misses), instead of only the rule word on the tally.

The frozen mutant pass mark (section 4) is missed: Delta chi2 +0.112 -> +0.386, same sign, LEVEL -> LEVEL. By section 3
the word is therefore NO WORD. Recorded as the result; nothing was changed to avoid it.
