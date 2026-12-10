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

## D2: two control findings in the first grade attempt (written before any candidate word was read)

The first grade run stopped on a code error (a scalar Z on zero-perturbation candidates, fixed by broadcasting) after
printing the controls and the e2 feasibility summary only. Two controls flagged problems:

1. **G13a linearity failed for (e2): 1.2e-6 / 2.4e-8 against 1e-9.** The cause is X2's `project_floor`, which G13a's
   `dsig_M` uses. It interpolates log rho and floors rho <= 0 to 1e-300, so e2's deficit shell (a negative density)
   was dropped, leaving the lobe alone. The slip and disformal kernels are not affected: their lensing density is a
   Yukawa smoothing of a positive density, positive everywhere, and their linearity reads 0.0.
   - **Fix:** the lobe and the deficit are projected separately as positive densities and subtracted. That is
     MASTER_CHARGE's own route for its compensated shells.
   - The 93 superseded G13a parts are kept, git-ignored, in `parts/superseded_floor/`. All e2 shapes were recomputed.
   - The G11a harness interpolates rho linearly (`cyl_from_M3`), so it handles negative densities, and its linearity
     reads <= 2.2e-13.
2. **K3 failed by far: |Delta ESD| / model about 62 at the graded radii, against 1e-6.** A uniform density out to the
   harness's 100 Mpc grid (and the neighbour term's shorter projected grids) is not a uniform sheet on those grids. The
   frozen line ignored the finite projection boxes. That makes it a mis-specified control, not a physical signal.
   **Per section 5, (e1)'s word is NOT EVALUABLE.** The analytic statement (a static w < 0 component is uniform to
   1e-5, so Delta Sigma = 0; the scalar's stress is <= 6e-6 per the audit) is printed as information only. K3 bears on
   no other candidate: every other Delta M has compact support or tends to a constant enclosed mass.

## D3: evaluability per candidate, information-only prints, and the residual e2 nonlinearity (written before RESULT)

1. **Evaluability is decided per candidate, from the controls that bear on its rows.** Section 5 says a failed control
   makes "the affected row" NOT EVALUABLE. The first grade script read that globally, so one control failure (e2's G13a
   linearity, or K3) would have blanked every candidate, including form B, whose K0 reproduction is exact.
   - The rule now applied: K0, K1, MUTATE and K2 bear on every candidate. Linearity is taken per family (d2 kernel, e2
     shells) and per row (G11a, G13a). K3 bears on (e1) only.
   - Result: (e2) and (f) are NOT EVALUABLE by the letter, because e2's G13a linearity fails. (e1) is NOT EVALUABLE
     because K3 fails. (a), (b), (c), (d1) and (d2) are evaluable.
   - The Lean certificate takes each point's own control flag (`pt["evaluable"]`), so NOT EVALUABLE certifies as word 0.
2. **e2's G13a linearity after the D2 fix still reads 1.2e-6 / 1.6e-8 against 1e-9.** The rest comes from log
   interpolation at the sharp shell edges inside `project_floor`, applied now to two positive shells. This is a fraction
   of a percent of the response. The word follows the letter: NOT EVALUABLE. What the number says is printed beside as
   "substance", never as the word.
3. **Information-only prints added after the frozen text, none of which changes a word:**
   - the (c) table: the D needed to close G13a against D_max, with the photon-GW Shapiro delay;
   - for (d2), the smallest eps closing G13a and its CMB-lensing sigma;
   - for (e2), the shapes with the smallest |Z_out| inside feasibility, with G13a computed directly and unscaled, as a
     check on the unit-response sum;
   - rule 6 accounting: the region charge moved inside r_ta per 5.41 M_b;
   - the auditor's pair-weighted regrade at each best point.
4. **The best-point rule (the maximum of the two distances to the line) can pick A = 0 or eps = 0.** That happens when
   G11a's distance dominates and nothing moves it. Both the word and the card are read at that best point. The
   smallest-|Z_out| point is information only.
5. **(f) cards: G4, G8 and G9 are NOT GRADED only when eps > 0.** Those rows have no covariant action for the slip
   envelope. At eps = 0, (f) is (e2), and the rows carry over from the base.
