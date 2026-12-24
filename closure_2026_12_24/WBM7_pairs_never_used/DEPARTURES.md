# WBM7: departures from the frozen criteria, and choices they did not spell out

1. **A second reading was added (`ADDENDUM_A.md`, committed before any weak-pull speed was read).** Reason: K5 failed on the strong-pull pairs. Three colour limits were tried there (0.10, 0.05 and 0.00 mag redder than the middle line; strong-pull level 1.039, 1.026, 1.020) and the middle one was taken. The frozen reading stays the main one.
2. **One row was added to the frozen reading**, as the addendum says: "excess by expected error put right". It reads FAVOURS NEWTON (-0.19 / -0.13), the lowest shares of that reading.
3. **A rule not spelled out in the criteria.** A row gets no distance from either law, and so reads CANNOT TELL, when its free speed scale is more than 5% away from that of Newton's skies. This is WBJ1's rule, taken relative to the skies. It hits nearly every row of the frozen reading, because the new pairs are too fast overall. The shares do not depend on it.
4. **Chance pairs were counted with 30 shifted skies.** The chance probability in the big list exists only for the old candidates.
5. **Known doubles** were removed with ESA's full lists already on disk. Third stars fainter than Gaia's limit were not searched for.
6. **Computing only.** The first steps ran with three processes; after the lead's message everything ran under `nice` with one. Only this lane's own chain was stopped and restarted (`run_rest.sh`). No sky, check or voting row was cut.
7. **Overlap with earlier work.** A few of these pairs were touched before by a side row of RAW2 and by early seed lanes. None is in the 20,472 pairs of WBM2 and WBM3.
