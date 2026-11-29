# DTR1 AMENDMENTS

## A1 (2026-11-22, written BEFORE any script was run or any number of this lane was seen; not post hoc)

Section 3 (P) defines r_ta,gal from rho_ta directly. A CLA2 run's own r_ta is the particle radius where the enclosed
density first drops below rho_ta, so it satisfies that formula only to the particle discreteness (~1e-4), which would
make KA4's 1e-6 tolerance fail for a bookkeeping reason. A1: r_ta,gal = r_ta,j (M_b / M_b,j)^(1/3), with M_b,j the run's
own baryon mass as CLA2's `analyse` defines it. This is the same self-similar variable y = r / r_ta (fixed rho_ta),
anchored on the run's measured r_ta; r_floor scales the same way. Nothing else changes.

## Code corrections after the first attempt (2026-11-22, disclosed; criteria unchanged)

The first attempt (`run_dtr1_first_attempt.txt`, kept) printed the KA lines and reading R, then crashed in reading P.
- C1: KA1 printed rms 0.0560 vs PD1's 0.0563: my transcription of PD1 had dropped PD1's leftover term (share beyond the
  phantom, galaxy-traced). Restored as in pd1.py (`halo_of`, `m_left`); KA1 then reproduces 0.0563 / 0.0558, median
  R_trunc 186.1 / 169.4 kpc. Affects KA1 only.
- C2: KA4 printed 6.5e-4: the delivered profile used linear interpolation between particle radii; CLA2's F is the step
  sum of m over r < R. Changed to the step sum; KA4 then 6e-14. Affects reading P only (which had not yet produced a
  number).
- C3: an index bug in reading P (crash) fixed. Reading R's code was not changed by C1-C3; its lines are identical.

## A2 (POST HOC, after numbers): KA3 tolerance

KA3 as frozen ("r_t / R_k = 1 to 1e-3 for every galaxy") FAILS: max deviation 0.30. Cause: CLA2's `rowval` interpolates
log R_k and the demand linearly between RRG1's nodes and clamps outside 8.0-11.5, so X^-1(demand) r_M and R_k disagree
off-node (6 SPARC galaxies lie below log M_b 8 or above 11.5) and by up to 1.8 % between 8.0 and 9.0. At RRG1's nodes the
deviation is 1e-6; over the dwarf and control samples it is <= 0.66 %, which moves r_t by under 1 % against r_t / R_last
>= 1.7 at the 16th percentile. Frozen consequence: lane word NO VERDICT on both footings. Under A2 (KA3 checked at the
nodes to 1e-3 and over the graded samples to 1 %), the words are reported as "under A2". The D definition (CLA2's
denominator) is kept, so D means exactly what CLA2 means by it.
