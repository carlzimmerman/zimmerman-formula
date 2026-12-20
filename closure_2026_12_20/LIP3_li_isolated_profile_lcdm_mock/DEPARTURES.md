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

## D2 (2026-12-20, after mutations M3 and M1, before the graded run): KM1's position clause

Mutations M3 and M1 were run first (as LIP2's D1) and both bit as registered: with the mock's halo masses tripled the
primary line's data / model at 0.5-1.1 Mpc falls to 0.421 of its value; with the data replaced by the LM model, LM
PASSES and form B is further by 156.6 (canonical) and 126.7 (alt). Those runs also printed the mock controls, and
**KM1 FAILS as frozen**: its clause "positions inside the box" is not met. The file's x and y run from -7.80 to
251.95 Mpc/h (z is inside 0 to 250). A look at positions only (nothing graded): 70,621 of 13,860,936 records (0.51 %)
lie outside in x or y, centrals and satellites alike, median overshoot 0.5 Mpc/h, largest 7.8.

**As frozen the lane therefore reads NOT EVALUABLE, and the graded run prints that first.** The clause was mine and was
wrong about the file: the box is periodic and the veto code already wraps every coordinate (a k-d tree with periodic
boundaries, checked against a brute-force search in KM5, 0 disagreements in 1,000). Amended clause, from here on:
every position lies within 10 Mpc/h of the box, positions are wrapped periodically, and the share outside before
wrapping is printed. The other KM1 clauses stand (record length; density of massive centrals, which read 1.22 times
the catalogue's). The word printed under this departure is labelled as such.

Seen from the mock so far, beyond the above: the veto's overall kept fraction over all mock candidates (0.194 on
observed masses, 0.195 on true masses; most candidates are dwarfs, so this is not comparable to the catalogue's 0.46
until weighted by mass, which the graded run prints), 756,165 candidates, 1,560,833 galaxies above 10^8.2, central
share 0.681. No graded line on Li's data from the mock has been seen; the size of LM against form B in chi^2 on the
covariance (M1) has.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing.
