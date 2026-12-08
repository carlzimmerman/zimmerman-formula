# SFA1 departures (committed alone, after stage 2 ran and before the result file)

Written 2026-12-08 12:37 UTC. Stage 2 has run once (outputs committed unedited, local bca628f563). Its numbers were seen
before this file was written; that is stated, not hidden. Nothing here re-runs or edits a graded row.

**The frozen word stands: NOT EVALUABLE.** Control KR failed in stage 2: peak RSS 3.115 GB against the frozen
3.0 GB line (stage 1: 2.90 GB). The criteria say a failed control makes the lane word NOT EVALUABLE and that a
reading may be given beside it only under a departure committed alone. This file is that departure.

## D1. KR is a resource control

KR checks one thread, niceness and memory. It guards the machine, not a number: no bins, Cassini, planets, band
or health value depends on peak memory, and every physics control (K0 to K6, MUTATE, TWR1's own KP, K0b, K2)
passed in stage 1 and again inside the stage 2 run. Under D1 the rows of stage 2 are read as computed. The
literal word is still NOT EVALUABLE and is quoted first wherever the reading is quoted.

## D2. Two health rows of the Gaussian member in exact arithmetic

Stage 2 prints FAILS for H2 and H3a. Both come from the Gaussian member only, and from double precision:
exp(-k^2 ell^2 / 2) underflows to 0.0 above k ell of about 38.6, so the coded test "K^ > 0 on k ell from 1e-4 to
1e4" and the coded strict-monotone test on K^2 / k^2 see exact zeros. The frozen rows are statements about the
symbol, which is positive for every real k. Under D2 these two rows are evaluated in logarithms
(ln K^ = -k^2 ell^2 / 2 for GA, -ln(1 + k^2 ell^2) for Y1) by `sfa1_d2.py`, which computes nothing else.
The Y1 member's rows held as coded and are not touched. The stage 2 health word as printed (NOT HEALTHY) is
kept on record beside the D2 reading.

## What the departures do not do

They do not change a line, a grid, a member, a seed or a threshold. They do not re-run stage 2. They do not
turn the lane word into anything but NOT EVALUABLE. A finer ell grid or another kernel is an addendum with its
own frozen criteria.

kappa = 1/2 and 5.41 FITTED. Changes no gate word. Adopts nothing.
