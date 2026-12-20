# LIP3 DEPARTURES (append-only; each entry written before the number it affects)

## D1 (2026-12-20, before the mock is on disk): what ran before the download

The script was run once without the mock file, to exercise the controls that need no mock, and it stopped there as
designed (exit 2, nothing graded). Its output is kept as `lip3_nomock.out` / `.json` so the name `lip3.out` stays for
the one graded run. KM2 passed with ten planted cases (the eight of the criteria and two for the completeness clause),
KM3 and KM4 passed. Mutation M2 (veto mass test inverted) was also run, since it needs no mock: KM2 fails on seven of
the ten cases and the lane reads NOT EVALUABLE, as registered.

Two guards were added to the script before its commit and are part of the committed version: coordinates that a
modulo leaves exactly on the box edge are set to zero, and a file whose size is not a multiple of the record length
stops the run as a failed KM1.

The mock snapshot's redshift is 0.1865 and its BN98 virial overdensity 117.6 times the critical density; a virial mass
of 10^13 Msun converts to M200c 10^12.92 in the lane's convention.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing.
