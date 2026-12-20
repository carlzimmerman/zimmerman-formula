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

## D2 (2026-12-20, after the download and mutations M4, M3, M1; before the graded run): record, no change

The file arrived whole (2,807,485,395 bytes, equal to the server's header; sha256 4500856497878376...d0a14d1d).
Nothing in the criteria or the script is changed by this entry. The three mutations that need the file bit as
registered:
- **M4** (masses read as Msun/h): unit closure reads +0.1676 dex, the clause fails, NOT EVALUABLE.
- **M3** (halo masses tripled): LM's data / model at 0.5-1.1 Mpc falls to 0.418 of its unmutated value (line 0.75).
- **M1** (data := LM model): LM PASSES; LCDM CLOSER on both footings.

Seen from the second mock before the graded run, all of it from the mutation runs' control lines: the file's layout
and unit labels are as the documentation described (positions and r200c in comoving kpc, masses in solar masses,
velocities in km/s; h 0.68, Omega_m 0.3, z 0.1920 in the attributes); **KM1 passes every clause**, with the unit
closure at +0.0001 dex over 3,845 haloes and every position inside the box; KM3s 2.3e-8 dex; KM5 0 disagreements in
1,000; 51,040 galaxies and 478,980 haloes; 20,084 candidate centrals above log M* 9.1, of which the veto keeps 0.349
(0.341 with the completeness stand-in); 0.36 % of candidates have no positive host m200c; the density of centrals
above log M* 11.0 is 0.69 times the catalogue's (I had expected it above 1). The M3 and M1 outputs also hold the
unmutated LM line itself; I read only their bite lines and the lines above, not the graded numbers.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing.
