# HLZ1 departures from FROZEN_CRITERIA.md (origin b6147b30c2)

## D1 (before the code commit; before any graded target number)

- Development smoke runs of control K0a only (Plummer, no graded target) were made while writing `hlz1_core.py`:
  at dR = b/20, growth 1.08 the inner points missed the 0.1 % line (max 0.28 %); at dR = b/40, growth 1.04 they met it
  (max 0.06 %). K0a's grid is therefore dR = b/40, growth 1.04 (the criteria fixed the line, not this grid).
- Production growth factor 1.05 (criteria: 1.06) for every target grid; dR = (smallest scale length)/25 and
  dz0 = (smallest scale height)/6, R uniform to 1.5 x the largest graded radius (or 3 R_g), box 300 x that radius.
- Outputs are per stage (`hlz1_<stage>.out` / `.json`) rather than one `hlz1.out`; per-solve checkpoints in `work/`.
- K1 ladder: the disc-grid thinnest / thickest deep models and one thin bright one, and 3 HUDs (first, middle, last
  of RAW10's usable order); the MW middle row is checked against PSR1's independent AQUAL values (information line
  2 %, K_z) instead of a ladder of its own.
