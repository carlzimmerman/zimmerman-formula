# FTG2 DEPARTURES (append-only)

Criteria: `FROZEN_CRITERIA.md`, committed alone first (local 622e3a0b2a, origin 5d1cefa5f5).

## D1 (2026-12-07, PRE-RESULT: committed alone before `ftg2.py` exists or has run): K1's target value

Section 4 K1 says the script must reproduce FTG1's used Delta chi2 "-1.679 to 1e-3". That number is a mis-copy: FTG1's
RESULT prints -1.68, and `ftg1.json` (c14ec3e741) holds `dchi_used` = -1.6818881870190927. K1's target is therefore
FTG1's own `ftg1.json` value, -1.68189, to 1e-3, with signs 2 / 2, as the criteria intend ("FTG1 reproduced"). Nothing
else changes. No FTG2 number had been computed when this was written.
