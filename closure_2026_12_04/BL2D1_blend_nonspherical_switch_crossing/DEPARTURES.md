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

## D3 (diagnosis of the KA-a failure; written after the sph outputs were committed in 2dfb60217b, before any deformed run)

Seen: all sph numbers in `bl2d1_grade.out` (KA-a fails on T0 only; every jump statistic and every T_half reproduce
BL3). Diagnostic `diag_sph.py` (sphere only, form_b0.8 at 800 / 1600 / 3200, outputs `diag_sph_form_b0.8_*.json`):
the angular deviation of J from its ring mean stays at round-off (1e-12 to 2e-11) until the J <= 1/2 event, then
grows exponentially in the compressing cells just outside the switch (a = 1.02-1.06), with a grid-scale angular
pattern (dominant period 4 cells at 1600 and 3200, 5.3 at 800) largest next to the axes. Growth rate: 236, 403, 832
per unit time at N = 800, 1600, 3200, i.e. roughly proportional to 1 / d(alpha). It reaches J <= 0 in one cell before
the spherical solution does, which is why T0 comes early.

Reading (no line changed): this is a grid-scale growth on the SPHERE, in the post-J <= 1/2 window that BL3 / AC20
already flagged as where stiff-side shocks form (a weak-solution matter). A 1-D code cannot carry it, so BL3 could
not see it. Whether it is a property of this scheme (no artificial viscosity, averaged nodal gradient, no hourglass
control) or of the continuum flow is NOT settled here; the growth rate rising as 1 / d(alpha) fits either a numerical
high-k instability or a Hadamard-type one, and the sphere is a case BL3 graded as passing in 1-D.

Consequence, by the frozen section 4: the sph known answer FAILED, so the lane's word is NOT DECIDED (KNOWN ANSWER
FAILED: T0 in the post-J <= 1/2 window). That word is fixed now, before any deformed number. The l1 and l2 runs go
ahead unchanged as INFORMATION: their jump statistics (C1 jump and order, C2, C3) and T_half are measured at times
(t_meas = 0.01; T_half 0.03-0.23) before the growth window and are reported with the frozen lines; their T0 and the
crossing-zero line are reported but flagged as contaminated by the same growth.
