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

## C2 (compute note): the sky-input file (coordinating session's option (i))

On the coordinating session's word, a second single loader run (`pg4_prep.py --what gls`, same conditions as C1) writes
work/prep/GLs_<sample>.pkl holding only what the forward model reads. Where the record's star table is read: `td1_lib.mock_cx`
reads phot_g_mean_mag1/2 and star 1's pmra1, pmdec1 (perspective term, the system's motion); `pz1_scan.cut_win` reads
parallax_error1/2, pmra_error1/2, pmdec_error1/2; `star_response_x` reads the magnitudes; L1 / L2 (Cholesky factors of each
star's astrometric covariance) are carried precomputed. Star 2's proper motion and both radial_velocity columns are not
read by the forward model, so they are simply not written (no substitution is needed: a mock sky never uses star 2's
systemic motion). vr_meas (the system's measured radial velocity where present, as the record defines it) is written as
the systemic motion, as allowed. The c dict (separation, masses, distance, l, b, position angle, R_chance) and the mock
orbit pools carry no velocity. The script asserts the exact star-column list and fails on any other velocity column; a
planted-column twin (pmra2 added) must make it fail, and is run before writing. Known answer before any new sky is graded:
skies drawn from the file reproduce DR4PG2's PT sky 0 (A = 1, TP6c and BLa), DR4PG1's D sky 0 (A = 0), DR4PG2's T sky 0 and
DR4PG3's K8f_TP6c sky 0 bit for bit, both samples.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (before any stage-A number was read; compute)

**Seen:** the first 50 fits of stage A at tau = 0.01 (BLc, DR4PG2's NR 0-49), only to check them against DR4PG3; no
mean, no pass/fail read. **Measured:** about 12 s per fit with 2 niced processes beside another lane's 6-core search, so
the frozen plan (stage A up to 2,000 fits; about 14,000 CPU-s of calibration per cell) does not fit 8 hours.
**Changes:**
1. tau = 0.01 is DR4PG3's own setting, and DR4PG3's committed calibration fits of the same NR skies are this computation:
   the 50 fits redone here are identical to DR4PG3's bit for bit (max |difference| 0 in A and sigma_A). Stage A reads tau
   = 0.01 from DR4PG3's fit files and computes only smaller candidates.
2. Stage A halves are NR 0-59 (select) and NR 100-159 (verify), 60 skies each, for every candidate (marks unchanged).
3. Order: A, then C for BL only, the fresh skies, the calibration of BLc, then BLa; stage B (the TP6 sampling-noise test),
   C for TP6 and the TP6 calibrations run only if the budget still allows. A cell not calibrated within the budget is
   NO WORD (COMPUTE), with the remaining job list. Calibration counts and marks of every calibrated cell stay as frozen.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## C3 (compute note): up to 4 processes at 1.5 GB each

On the coordinating session's word (workers measured at 0.79-0.90 GB peak resident): up to 4 processes, each at most 1.5 GB
resident (checked on each stage's first chunk), under the same memory / swap / disk checks; back to 2 if memory free falls
under 35 %. The extra processes are used to run, after the BL cells in D1's order, the TP6 sampling-noise test and the TP6
calibrations, so that no cell ends as NO WORD (COMPUTE); if even 4 processes cannot finish in about 8 hours, the coordinating
session is told which cells would be left before they end on compute.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## C4 (compute note): wall time extended by up to 2 hours

On the coordinating session's word: the wall budget is extended by up to 2 hours beyond the 8 so that the TP6 sampling-noise
test and the TP6c and TP6a calibrations finish (no cell ends NO WORD (COMPUTE)); same machine checks. Each BL cell is
reported as soon as its calibration is committed and, if it passes every line, its one data run is made then (the data
script runs per passing cell and skips cells already run; its output files are named by the cells of each invocation so a
later invocation does not overwrite an earlier one).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## C5 (compute note): companion-population sky jobs

The fresh BL skies are complete. The companion-population V-sample sky jobs (HI, TC; DR4TR1's companion draw over every V
pair) peaked at 1.53-2.04 GB resident per worker for about 3 minutes (memory free 94 %, swap flat), over C3's 1.5 GB; the
no-companion skies stayed at about 1.3 GB; reported to the coordinating session. On its word, the TP6 companion-population
sky jobs (TC_TP6c, TC_TP6a, 60 each, frozen counts kept) run at up to 2.2 GB each with at most 2 processes and nothing
else from this lane beside them, started at >= 40 % memory free with swap flat across two reads. Fit workers stay at
1.5 GB or under, 4 processes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D2 (machine guard, the coordinating session's own guard; committed before use)

While the local model is resident: disk floor 158 -> 156 GB (decimal, statvfs / 1e9; not lower, the epoch fetch stops near
154), memory floor 35 % -> 30 % free, swap rule unchanged (not rising by more than 256 MB between checks), at most 2
processes of at most 1.5 GB each for the rest of the lane (not 4). Checked before every dispatch; below 156 GB the lane
pauses and waits. If after 45 minutes of waiting under these floors nothing has been dispatched, the lane stops: it
commits what exists, writes RESULT.md with BLc's failed calibration as the lane's reading and BLa / TP6 as NOT RUN
(machine), and hands back. Nothing else changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D3 (machine guard, the coordinating session's own guard; committed before use)

The local model is no longer resident. From the next dispatch boundary (no running fit killed): up to 6 processes, each
at most 1.5 GB, when memory free is >= 50 % at the start of a stage; at most 2 processes when it reads under 50 % there;
dispatch waits while it is under 30 % (as D2). Disk floor 156 GB and the swap rule unchanged. Nothing else changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
