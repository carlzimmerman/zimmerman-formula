# JLS1 departures (append-only)

## D0: points the criteria left open, fixed as the code does them

Written with the code, before any candidate number was seen. None of these moves a line or a grader.

1. **(c) range choice.** The disformal word is graded at D_max for each r_s on the (d2) grid. The r_s whose move is
   largest (G1M logA change plus |Delta Z_out|) is reported, so the word errs toward MOVES.
2. **(d1) range choice.** The same rule at |eta - 1| = 1e-4.
3. **e2 cluster normalization.** A is per unit of 5.41 x M_b, where M_b is `baryons_record`'s baryons inside each
   cluster's r_ta, per h. The galaxy normalization is the harness's M_b. Lobe and deficit are applied on top of the
   cut S1 model.
4. **e2 feasibility.**
   - The available density is sampled at 200 points across the deficit shell.
   - Galaxies use the lens histograms of the four bins, with the CENTRAL shifts (+0.095, early type +0.15), as the
     harness stacks them.
   - The mean cold density is 5.41 x 6.2045e9 (1 + z)^3 M_sun / Mpc^3 (`mc_common.RHO_B0`, physical at the bin's z).
5. **(f) grid.** eps in steps of 0.02 on [0, 1] and A in 51 steps on [0, min(A_max, 3)], for every (r_s, e2 shape)
   pair. This is coarser than (d2)'s and (e2)'s own grids, and is stated as such.
6. **Card bookkeeping.**
   - A G10a row that reads NOT GRADED leaves G10 at FAILS: it already fails through G10c.
   - A Pal 4 shift marks G6 as NOT GRADED.
   - (d2) and (f) mark G4, G8 and G9 as NOT GRADED: there is no covariant action, as frozen.
7. **The fast grader** is the record's `grade` written as quadratic forms in the amplitudes (the model is linear in
   them). K0 checks it against `NS['grade']` to 1e-9.
8. **Information regrade data.** The auditor's regrade is taken from `K1000 / RAW11_D8_reweighted / <footing> /
   pairweighted` in `raw11_w10_pair_regrade.json`.

## D1: run mechanics (written during the G11a stage, before the grade script was run)

1. **First launch failed.** All seven workers stopped on `zipfile.BadZipFile: Bad CRC-32 for file 'xta.npy'`. The
   forked workers shared the rule-6 layout's lazy npz handle (`rgk1_layout.npz`), the trap MASTER_CHARGE notes in its
   code. Fix: `load_g11` makes every npz table in the harness namespaces eager before forking. The failed log is kept
   as `run_attempt1_badzip.txt`. No part file was written.
2. **Lean path.** Under CPU contention a full `components` call took 5-7 min per job, about 4 h in all. The harness
   also computes the two-halo term a2 and T1, which `assemble(a="a1")` never reads. `jls1_core.lean_components` calls
   the same harness functions for base, a1 (EFG1's A2 line, `nb_esd_ex`) and host, and skips a2 and T1. Before any
   job ran, it was checked against the full harness's stored vectors: `zero` canonical and `d2_rs0.1` alt, max relative
   difference 0.0 on both (`run_main.txt`). The six jobs computed on the full path (zero and d2 r_s 0.03 and 0.1, both
   footings) are kept.
3. **G13a stage.** The G13a unit responses run in their own background stage (`jls1_run13.py`, 4 workers), not in the
   grade script. They are small JSONs with no disk growth, so that stage is not under the disk watchdog.
4. **Seen before the grade.** While testing the G13a path (K0, K1 and MUTATE, all passing exactly), one candidate
   number was printed: the (d2) unit response at r_s 0.3 Mpc, dU/base about 0.92 on G-OUT-M3. That puts the (d2)
   amplitude closing G13a near eps 0.3, as the by-hand guess said. Nothing was chosen from it.
