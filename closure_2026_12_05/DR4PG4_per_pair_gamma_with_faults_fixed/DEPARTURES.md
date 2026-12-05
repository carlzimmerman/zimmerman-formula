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
