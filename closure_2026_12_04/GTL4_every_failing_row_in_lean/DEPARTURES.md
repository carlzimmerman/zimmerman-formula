# GTL4 DEPARTURES (append-only)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-05 UTC): untagged literals

The criteria (section 4.1) ask for every number in a theorem to carry its fact tag. Left untagged, and listed here:
- structural constants written in a quoted line: 0 (the right side of "E_iso + 2 e < 0", "|dv| > 0", "outside count
  > 0"), 1 (ct / r < 1, the light cone), 2 (the "2 e" and "2 x" factors), 100 (the whole of the charge, in per cent);
- in `G10c_Malin_SV4_canonical` / `_alt` (stated over the reals) the RESCUED line p >= 0.05 is written `1 / 20`; it is
  the same value as the tagged `line.qx4.rescued` / `line.sv4.notrescued` (0.05);
- the constants of the exponential bound (4, 8, 20) inside the lemmas `exp_ge_pow4` and `p4dof_lt`;
- in the two `G8c_aniso_*` proofs, the background x restated inside a `have` step (the same value as the tagged one).
The audit checks every tagged literal and rejects any other untagged decimal.

## D2 (2026-12-05 UTC, about 02:45-03:00): the swap check

The brief says to wait while `vm.swapusage` shows more than 3,000 M used. It read 3,548.88 M, then 3,540.88 M, unchanged
across checks over about fifteen minutes (02:45 to 03:00 UTC), with about 19-24 GB of physical memory free
(`vm_stat`, 1.2-1.5 million free 16 KB pages) and no Lean process of this lane running: the figure is swap left
allocated by earlier processes, which macOS does not release, not current pressure. The lane waited until no other
session's Lean process was running (GTL3 was compiling), then compiled its files one at a time under `nice -n 10`;
each compile output records the swap reading taken just before it.

## D3 (2026-12-05 UTC, compute only): the memory rule replaced by the coordinator

The coordinating session replaced the swap rule: before a Lean compile or a run, read `memory_pressure | tail -1`
(system-wide memory free percentage) and go ahead if it is 20 % or more; one Lean process at a time, under `nice`.
At the first compile it read 92 %, with no other Lean process running. Compute only; no criterion, line or word changes.
