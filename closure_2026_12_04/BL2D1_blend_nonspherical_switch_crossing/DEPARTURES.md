# BL2D1 departures (append-only)

## D1 (compute only; before any run that produces a statistic)

The swap line of FROZEN_CRITERIA.md section 6 ("if used > 3,300 M, wait") is replaced, on the coordinating
session's instruction, by: before each run read `memory_pressure | tail -1`; go ahead if the system-wide memory free
percentage is 20 % or more. Reason: swap sat at about 3,540 M used for over an hour and does not drain while 14-24 GB
are free. One process only, `nice`, under 1.5 GB, each run checkpointed and under about 15 minutes, the lane under
about 2 hours of compute: unchanged. Read at the change: 93 %. No statistic had been computed.
