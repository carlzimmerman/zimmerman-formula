# FHS1 departures and choices the frozen text left open (2026-12-22)

1. **A slip in the first run, repaired.** The loader asked that DESI's REF_ID equal the Gaia id. REF_ID is 0 for faint stars, so 21 of 24 BHB lost their DR4 motions. The frozen text asks for no such thing.
   The blind repeat found it. The repaired run is the graded one; mocks, stars and mutations were all run again. f moved by 0.001 on both footings, no word moved. The first run is in `run1/`; its mocks are in commit `3ddbbfbd6a`.
2. **After the result, from the blind repeat:** five Keck stars are in no RR Lyrae catalogue (`fhs1_posthoc.py`, section 5), and two stars move too fast for their listed distance (section 6). The frozen word is
   kept as it fell; the cleaned value stands beside it.
3. The frozen text should have asked for two classifiers on the Keck stars, as it did for the proper-motion stars. It did not.
4. A gap in the known answers: nothing tested the conversion of proper motions to velocities. It was checked after the run against astropy (1e-4 km/s), when the fitted drift looked odd.
5. While checking the five stars, Gaia's quasar label was first read as evidence that three of them are quasars. DR4 gives that label to 161 of 174 confirmed RR Lyrae, so it is not used.
6. Rotation is coded as v_phi x sin(angle from the axis), so that it vanishes on the axis. v13 was run with both signs.
7. The satellite circles are applied to the radial-velocity lists too (section 4 of the rules). The counts in section 2 of the rules were made before that cut and out to 140 kpc.
8. M3 (no sideways motion) moved f by 0.8 of an error. The program calls a mutation biting only beyond 1 error, so it prints "does not bite". The frozen text asked that it move f.
9. The mocks' true drift (0, -17, -31) was frozen as written. The Clouds' tug would give (-, -, +); the last sign is wrong as physics and does not matter, because the drift is free in every fit.
10. The fetched tables are not committed; `data/README.md` has the queries and hashes. While the blind repeat ran, every file with a result was kept outside the repository.
