# DR4PG6 departures (append-only; each entry committed alone before it is used)

POST HOC IN DESIGN; POST HOC with respect to the data velocities (seen by DR4PG1). Information only. Registered label
UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (compute; before any grading sky was used, before stage C or D)

The forward model run over every V pair with the companion population reached 1.5-2.0 GB resident per process in DR4PG4
(its note C5), over this lane's 1.5 GB cap. This lane's companion-population grading skies (C, HI, LO, TC_BLc, TC_BLa) are
therefore drawn in two halves of the sample's pairs (even and odd positions), each half a separate `sky_cx_A` run with seed
s (first half) and s + 500,000 (second half), crng [seed, 900 + id] as frozen; the two halves are joined into one sky. The
pairs are independent in the forward model, so the sky's distribution is unchanged; only the realisation differs. The
TW0 families (CALNR, NR, P, K8m, K8f) are drawn whole, as frozen. Nothing had been read from any grading sky.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D2 (compute; coordinator's stop for the shared disk, 12-06 17:55 UTC, during stage C, before lambda was read)

The coordinating session stopped this lane's stage-C processes with SIGTERM at 17:55 UTC on 12-06: free disk on the shared
volume fell to 148 GB (decimal), below the stop line of the owner's priority job. Interrupted: stage C's fits of the 200 CALNR
Newton skies on the 16,384-sky tables, for both cells (BLc and BLa); one chunk (C_CALNR_BLc_000) had finished, the rest had
not. Every stage-C output (that finished chunk included) is discarded and stage C is re-run whole; no lambda had been
computed or read. On the coordinator's terms, for the rest of the lane: nothing is dispatched until free disk (statvfs,
decimal) has read at least 160 GB on three checks 5 minutes apart; then at most 4 processes while memory free is below 60 %
(the local model loaded), up to 10 otherwise (the 30 % / 40 % memory floors and the 256 MB swap rule unchanged); the guard's
disk floor is raised from 156 to 158 GB. If the hold lasts more than 6 hours, the lane hands back what exists with the cells'
stage reached and NOT RUN (machine) for the rest. No frozen line, mark, twin or seed changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D3 (compute; recorded 12-06 after the reboot, before BLa's stage D fits)

Machine-rule breach in BLc's stage D fits (12-06, before the owner's reboot at about 20:08 UTC): the lane's per-process cap of
1.5 GB resident was exceeded. The stage's guard checked only the first fit chunk against 1.5 GB (it read 1.42 GB) and then
ran the rest with 10 processes; later chunks reached 1.51-1.61 GB (C L2, K8m, K8f, NR L0-L2) and 1.88-1.92 GB (C, second path
S2). Lane peak 1.92 GB per process, at most about 19 GB in all on a 64 GB machine; the memory floors, swap rule and disk
floor held. The fits themselves are unaffected: all 128 chunk files were checked present, whole (lengths k1 - k0, finite) and
written atomically; none is refitted. BLa's stage D runs the same code, so the same peaks (up to about 1.95 GB per process)
are expected; it runs under the coordinator's post-reboot terms (disk floor 158 GB; 10 processes only at >= 60 % memory free
and the local model not loaded, else at most 4), and the coordinator is told before launch. No frozen line, mark, twin, seed
or number changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D4 (compute; 12-06, BLa's stage D, after the coordinator's go for up to 10 processes past the 1.5 GB cap)

BLa's stage D stopped at its own first-chunk check (D_C_BLa_LLC_none_60, peak 1.61 GB > 1.5 GB; that chunk's fit file was
written whole and is kept). The coordinator confirmed that the 1.5 GB per-process cap was an operating guard and that about
20 GB in all is acceptable while the local model is not loaded. The first-chunk check in `pg6_run.run_fits` is raised from
1.5 to 2.2 GB; memory is watched every 2 minutes during the run (not only at the first chunk), and if memory free falls below
60 %, the local model loads, or free disk falls below 160 GB, all but 4 fit workers are paused (SIGSTOP, no work lost) until
it clears. No frozen line, mark, twin, seed or number changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
