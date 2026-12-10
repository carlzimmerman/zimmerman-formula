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

## D2 (after the first controls run; before any graded target number)

K0b (slab) at dz0 = h/40 read max |err| 1.10e-3 against the 1e-3 line (FAIL), at the single point nearest the plane
(z = 0.2 h), identical for AQUAL and QUMOND (-0.1096 %); every other point <= 0.022 %. It is the second-order
readout error of the cell-centred gradient. K0b's grid was refined to dz0 = h/80: max |err| 2.73e-4 (4.0 x smaller,
as second order predicts), PASS. The failing run is kept as `work/k0b_dz40_FAIL.json` (git-ignored work folder;
numbers quoted here). No solver code changed.

## D3 (post hoc, after every stage; nothing graded changes)

- MUTATE M4 (a0 x 10 on the HUD primary) DOES NOT BITE: the class median S_A moves -0.0005 dex (line 0.02), both
  footings. The mutation was badly designed, not the wiring: at their graded radii the HUDs sit at y = g_N/a0 ~ 0.01-0.05,
  and in the deep regime the AQUAL / algebraic ratio depends on the geometry only (the disc grid shows S_A at fixed
  shape is the same to 0.01 dex for Y = 0.03 and 0.003). The a0 wiring is shown to bite elsewhere: M1 (mu = 1) moves
  K0a by 88 %; the disc grid's S_A at 0.5 R_d goes from -0.025 (Y = 30) to -0.175 (Y = 0.003); and the MW K_z differs
  between footings by the amounts PSR1 printed (75.00 vs 70.84). Recorded as a failed mutation, not re-run.
- K1 ladder (HUD): S_A moved <= 6e-6 dex on the fine grid and <= 1e-9 with the doubled box (checked by hand in the
  work files because the printed 4 decimals read 0.0000).
- `hlz1_words.py` (words + Lean writer) was written during the runs, before any HUD number, and run once after.
