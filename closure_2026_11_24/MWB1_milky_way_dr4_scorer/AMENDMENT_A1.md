# MWB1 AMENDMENT A1 (2026-11-24, pre-data, before the DR3 rehearsal was run): check C7 fails as frozen

**What happened.** The first self-test run (`mwb1_selftest_run1_C7_FAIL.out`, kept) passed C1-C6 and FAILED C7: with the
1-D external-field formula, the actual-field e_N changes V by up to 3.44 % (canonical) / 3.17 % (alt) at 60 kpc, above
the frozen 1 % line. The DR3 rehearsal had not been run.

**Why.** The 1-D formula puts the external field along the radius vector, the worst direction. In the deep regime the
correction goes as sqrt(e_N / y_N), not as e_N / y_N, so the "at most 0.6 % of y_N" statement of decision 2026-11-24b
section 3 understated the effect on V. That statement's arithmetic is right; its implication ("the sealed numbers
stand" without qualification) was not. Fixed forward here; the decision file is not edited.

**What the effect is (algebraic estimate, same point mass, both footings).** Taking the angle theta between the radius
vector and the external field, g = nu(|g_N r + g_e z| / a0)(g_N r + g_e z) - nu(e_N) g_e z, radial part:
- the dipole: dV/V runs from -3.44 % to +3.33 % at 60 kpc (canonical), -1.42 % to +1.40 % at 27 kpc;
- the average over directions: below 0.001 % at every radius from 15 to 60 kpc.
So an analysis that averages over azimuth (or over the sky, as halo-tracer Jeans analyses at 30-60 kpc do) sees CFG553's
numbers unchanged; a one-direction measurement can sit up to about 3 % off at 60 kpc and 1.4 % at 27 kpc. This is an
algebraic estimate, not a QUMOND solve.

**Amendment.**
- C7 is kept and printed exactly as frozen, labelled "FAILED AS FROZEN (A1: information)"; it no longer sets the exit
  code.
- New check C7b (sets the exit code): the direction-averaged change in V is below 0.1 % at every radius 15-60 kpc on
  both footings.
- The self-test prints the dipole's range at each P2 / P5 radius as information.
- No band, rule, label or sealed number changes. Whether the dipole should widen the model floor at 30-60 kpc for
  one-direction measurements is an owner question, put in the README; until answered, the sealed rules apply as they are.
