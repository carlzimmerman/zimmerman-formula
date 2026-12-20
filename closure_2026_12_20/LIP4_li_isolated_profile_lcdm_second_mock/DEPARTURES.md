# LIP4 departures and run record

## D1 (2026-12-20, before the second mock was downloaded): the run without the second mock, and three notes

**What ran.** `lip4.py --mutate M2` (exit 0, bite as registered: the planted-case control fails on 7 of 10 with the
veto's mass test inverted) and `lip4.py` with no second mock on disk (exit 2 by design; outputs `lip4_nosimba.out`,
`.json`). Everything that does not need the second mock passed:
- LIP2's machinery controls and LIP3's KM2, KM3, KM4, re-run by the executed code: all pass.
- **KM4b** (the new estimator on 40 synthetic samples): mean log M_h at targets 11.0 / 11.4 / 11.7 is 12.358 / 13.085 /
  13.620 against the truth 12.360 / 13.080 / 13.620 (largest miss 0.005 dex, line 0.03). The unshifted window reads
  12.350 / 13.044 / 13.560: it leans low by up to 0.06 dex at the massive end, which is why the estimator was changed.
- **KM6 (a)**: LIP3's 147,048 kept first-mock centrals through this lane's estimator give data / model 0.7386 at
  0.5-1.1 Mpc, 0.986 of LIP3's printed 0.7490 (line: within 2 %). The direction was expected: LIP3's plain windows
  leaned slightly towards lighter haloes, so its line sat 0.010 closer to the data than the shifted estimator puts it.
  This is a small note on LIP3 (its error bar is 0.067); it changes none of LIP3's words.
- **KM6 (b)**: thinned to the second box's volume, six seeds read 0.760, 0.783, 0.673, 0.808, 0.795, 0.730; mean
  0.7582 = 1.027 of (a) (line: within 4 %); scatter **sigma_s = 0.050**. A mock of the second box's size therefore
  carries a sampling error of about 0.05 on this number before any difference in physics, comparable to the data's own
  0.067. The between-mocks label of criteria 6 (d) will call the two mocks different only beyond 0.10.

**Seen so far:** the above. Nothing from the second mock; the file is not on disk.

**Three notes, recorded before any number from the second mock.**
1. *Fallback wording.* The criteria say the window is widened "until it holds 50 (failing that, the 20 nearest in
   rank)". The script follows that literally: fewer than 50 in the widest window means the 20 nearest are used.
2. *One control more than the criteria list.* The script checks its two mass conversions (the simulation's 200c and
   500c to the lane's M200c) against an independent bisection, line 1e-4 dex, as LIP3's KM3 did for its conversion,
   and counts it among the controls (KM3s). The criteria's table omitted it.
3. *Cosmological constants.* Where the file's attributes carry h, Omega_m and z within 1 % of the criteria's values,
   the file's values are used; the criteria said only what happens when they are absent.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing.
