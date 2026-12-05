# DR4PG4 departures and compute notes (append-only; each entry committed alone before it is used)

POST HOC (the data velocities were seen by DR4PG1). Information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## C1 (compute note): one-off loader process for the light pair configuration

The record's loader (fa2_lib.load through DR4PG2's setup, with its hash checks) alone takes a process to about 2.5 GB
resident. On the coordinating session's word (conditions: single process, alone from this lane, started at >= 40 % memory
free with swap flat over a minute, cap 3 GB and about a minute, stopped and reported past 3 minutes or 3 GB), it runs once
in `pg4_prep.py --what cfg`, which writes to work/prep/cfg.pkl only: per sample the selected-pair index, star-type cell,
distance slice, the count of pairs, and the configuration quantities lg (log10 g_N from masses and separation), s
(separation), d (distance) and ruwe (ruwe_max). No data velocity and no quantity derived from one is written. Every fit
worker then reads this file instead of running the loader and stays at 2 GB or under (measured on each stage's first chunk).
The sky inputs (`--what gls`) are not written: the forward model's perspective term uses star 1's measured proper motion and
the measured radial velocity, so that step waits for the coordinating session's word.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
