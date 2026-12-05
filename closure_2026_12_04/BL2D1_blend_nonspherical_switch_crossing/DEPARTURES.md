# BL2D1 departures (append-only)

## D1 (compute only; before any run that produces a statistic)

The swap line of FROZEN_CRITERIA.md section 6 ("if used > 3,300 M, wait") is replaced, on the coordinating
session's instruction, by: before each run read `memory_pressure | tail -1`; go ahead if the system-wide memory free
percentage is 20 % or more. Reason: swap sat at about 3,540 M used for over an hour and does not drain while 14-24 GB
are free. One process only, `nice`, under 1.5 GB, each run checkpointed and under about 15 minutes, the lane under
about 2 hours of compute: unchanged. Read at the change: 93 %. No statistic had been computed.

## D2 (code bug fixed before any graded number was read)

The first runner pass on `sph` (jobs D m4 / m5 / m6 / n3 / v3smax / form_b0.4 at N = 800, E m6 / v3smax at 800)
ran with a sign error in `moment()`: the label order is clockwise in (rho, z), so every cell volume came out
negative, Pi = m / Vol was set to 0 and the force vanished (all rows gave identical statistics, E runs reached
t_max with no event). Seen: only that the rows were identical and that one D value at N = 800 was -0.00253 (pure
ballistic data). Those lines were moved to `work/discarded_D2/` (not in git) and are not graded. Fix: `moment()`
returns the volume with the sign flipped (vol0 > 0 checked in all three geometries). Nothing else changed; the
runner (`run.sh`) restarts all jobs.
