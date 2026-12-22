# MBF10 co-falling blind: departures from CANDIDATES.md (ffb2099755) and modelling choices

Information only; moves no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Each item says whether it
was decided before or after numbers were seen.

1. **The wide binary's S-COF has no state in the exact law (found after the first number).** A smoke run of the wide
   binary's S-COF gave largest x about 1.4e3 at the layer and a residual of about 265 g_ext. The check
   `mbf10_construct_check.py` shows why. The exact hold flux (1 - mu) |grad Xi| = a0 x/(1 + x) is below a0, so the radial
   flux can jump across a layer by less than 2 a0, and by less than 1 - F_in on the far side. The frozen layer asks for a
   jump of 3 mu_e a0 cos(theta) (1.97 / 1.83 a0 at the poles, canonical / alt) on top of the isolated inner flux
   F_in = 0.655 / 0.611 a0 (R = r_t,law). The outer flux would have to be -1.31 / +2.62 a0 (canonical) at the two poles.
   With the layer, the largest x near R grows as 1/eps: 162, 1417, 14051 for eps = 1e-3, 1e-4, 1e-5 (canonical r_t,law).
   Without it, x stays at 7.1 to 7.2. The same holds for R = r_t and on the alt footing. For Pal 4 (x_e = 0.092 / 0.084) the
   construction is regular: x is 0.3 to 0.5, the same for every eps. So:
   - the wide binary's S-COF word is NOT EVALUABLE: the frozen start is not a state of the theory;
   - its regularised run (eps = 1e-4, canonical MS, r_t,law) is information only;
   - the priority list changed: Pal 4's S-COF and the wide binary's S-SLOW moved up, and the wide binary's S-COF moved to
     the end.
2. **Negative half of the layer, and the step rule (after numbers).** The layer is negative on the host side. For
   negative charge density the record's dispersion, omega^2 = rho_tau [k^2/chi - 4 pi G] (V3 line 58; MBF6 RESULT 1.3), is
   negative at every k, so negative charge clumps.
   - In the first Pal 4 canonical S-COF MS run the clump formed near the axis on the host side at about 28.6 T. The
     acceleration there reached 1.5e4 (code units, g_ext = 0.092), and MBF6's stiffness step rule (0.25/Omega over all
     cells with charge) drove the step to 4e-6 T. The run stalled and was stopped (no record kept).
   - From the second Pal 4 canonical S-COF run on (every later run), the stiffness limit is taken over cells of
     positive charge density only. Those carry the oscillating modes, Omega^2 > 0. Cells of negative density are
     limited by MBF6's displacement rule 0.3 sqrt(r dln/|a|). Env MBF10_STEPRULE=all restores MBF6's rule.
   - Runs started before the change: the held-at-rest controls, the MUTATE controls and the wide binary's canonical S-REL
     MS (MBF6's rule; JSON without a `steprule` key). The Pal 4 S-REL runs were rerun (item 4).
   - Check: the Pal 4 canonical S-REL MS and the wide binary's canonical S-REL SS-HJ with MBF6's rule (tag `ruleall`)
     against the new rule; see RESULT_PHASE1.
   - The wide-binary check reproduced the new rule's run to 0.0007 through 7.2 T and was then stopped to save time.
     Its printed record is kept as `mbf10_dyn_WB_canonical_REL_SSHJ_ruleall_STOPPED.out`.
3. **Stop rule after the regularisation threshold (after numbers).** After the clump forms, the largest x reaches 1e4
   (the exact law has no Xi for that charge, as in MBF6 DEPARTURES 1). The momentum bookkeeping then drifts by factors
   of 1 to 4 of M_b g_ext t. Newton needs hundreds of refactorisations, and the run crawls (about 50 s of wall per
   diagnostic on the loaded machine).
   - From the third Pal 4 canonical S-COF run on (every later run), a run stops one plunge t_f after the first
     diagnostic with largest x > 1e3 and momentum drift > 0.2 (env MBF10_STOPREG=0 turns it off). The length reached
     is stated.
   - The post-threshold crawl took about a minute of wall per diagnostic, with x up to 2e5. From the restarted Pal 4
     canonical p1 on, the continuation after the threshold is 0.25 t_f instead of one t_f (env MBF10_STOPREG_TF).
     The Pal 4 canonical S-COF MS (r_t,law) under one t_f was stopped at 40.8 T, after 16 minutes of crawl. It was rerun
     under 0.25 t_f, so every S-COF record uses 0.25 t_f; its log up to 40.8 T is kept untracked.
   - Post hoc, the tables mark every run's t_reg: the first diagnostic with largest x > 1e3. The momentum drift is not
     used there: it reaches 0.1 to 0.13 in the first few T of the Pal 4 S-COF runs, long before any clump (item 9).
   - A3's 10 t_f run length is therefore not reached by runs that cross the threshold. Their S-COF word at 10 t_f is
     NOT EVALUABLE; the state at the last diagnostic before t_reg is reported.
4. **Crash when every particle had left the grid.** In the Pal 4 S-REL runs (after about 280 T) all the stripped charge
   was beyond 0.95 of the outer radius. The step rule took the minimum of an empty array and crashed at the end, so the
   first four Pal 4 S-REL runs (MS and SS-HJ, both footings) left no records. Fixed (the step falls back to the cap) and
   rerun.
5. **Runs stopped by me, no records kept:**
   - the first Pal 4 canonical S-COF MS (item 2);
   - the first Pal 4 alt S-COF MS (killed with its queue);
   - a debug run (tag `dbg`, files deleted);
   - two runs started before the fix of item 4 (Pal 4 alt S-REL SS-HJ, Pal 4 canonical S-COF MS);
   - the second Pal 4 alt S-COF MS and the first two Pal 4 canonical p1 runs (restarted under item 3);
   - the Pal 4 canonical p2. Its pulse starts at 1 scheduled t_f (42.9 T), after S-COF's threshold at 30.1 T, so it
     cannot test the state. It matched the unperturbed run up to the threshold and was stopped at about 41 T, with no
     record;
   - the first Pal 4 alt S-COF SS-HJ (item 20), and the nth32 and nth64 runs (item 16; their printed records are
     kept);
   - a duplicate of the wide binary's canonical S-SLOW MS started by a queue race (the first, finished record is kept).
6. **Held core charge.** The held charge is that of the core cells after the CIC spill of the first mobile cells (the
   frozen background), plus q_in. MBF6 counted the core cells' static charge. Wide binary canonical: 0.03733 against
   MBF6's 0.03837, so A(0)/g_ext = 0.9640 against 0.9630.
7. **Back-reaction.** It includes the held core's field force (CANDIDATES 2). The static self-pull P_0 is -1.99e-3
   (wide binary) and -4.1e-5 (Pal 4) in code units. F_h,0 is 2e-15 and 5e-14: both are subtracted.
8. **The negative-clump flag** (`t_collapse`) of the wide binary's canonical S-SLOW MS reads 0.0. That is spurious: it
   was set by the flag's first condition, which was then replaced by an absolute one (stiffness step < 1e-3 of the step
   cap, t > 0). The tables use t_reg instead.
9. **Momentum drift is a diagnostic only.** It is not meaningful:
   - for the held control (the holding force is not booked);
   - for the formation starts (mass appears at the body's velocity).
   Charge that leaves the grid, or is absorbed into the core (MBF6's rule), also changes it.
10. **Formation from the host's standing charge (S-FORM1, S-FORM2 (i)).**
   - The core holds only host charge (about 1e-6 M_b), so its inertia and its self-force are left out, and
     A = g_ext + (pull of the box's charge per unit baryon mass). This stays finite as M_b(t) -> 0.
   - The frozen balance correction removes the host charge's own uniform field at t = 0.
   - No inflow (found after numbers). In the body's frame the host charge streams away from the host at speed A t.
     No new host charge enters at the boundary; charge leaves at the grid edge (2000 r_M for Pal 4).
   - So the body sits in the host's stream only until the upstream reservoir runs out: about
     sqrt(2 x 2000 / x_e) = 208 T for Pal 4 canonical, about half of T_g. After that the box is empty.
   - The word rests on the run up to then and on the bound: the host charge inside r_h is 2.6e-5 of Q_EFE(<r_h) (Pal 4
     canonical), and the stream passes at about 39 code velocity units at T_g, against escape speeds near 1. Focusing
     would have to exceed 4000 to reach 0.1.
11. **Scheduled t_f.** T_r, T_g, T_c, the p2 pulse start and the wide binary's pulse length use t_f(sched) = 1.1 times
    MBF6's strip time. My own S-REL MS t_f is reported beside it. Where mine is shorter, the runs are longer than
    10 t_f in my units.
12. **Relaxation (P6) was not run.** The S-COF words come from the starts as constructed.
13. **The residual at release** is computed on cell centres (charge-weighted over the cells inside D, without the two
    layer cells), not on particles.
14. **Pal 4's screen:** the bare law only (as MBF6). The L* screen as adopted was not run.
15. **SS-HJ merge:** MBF6's mass-blind (v_min + v_max)/2 for all particles, of either sign of charge. The SS-HJ runs
    print a RuntimeWarning from it: empty cells give inf + (-inf). Those cells are never used, since only cells with
    two or more particles are merged. The warning lines were removed from the one printed record kept
    (`*_ruleall_STOPPED.out`), because they carry a local path.
16. **Resolution check of the clump (information, after numbers).** Pal 4 canonical S-COF MS (r_t,law) was rerun with 32
    and 64 angular cells (option `nth`, tags `nth32`, `nth64`; MBF6's grid has 48). Question: does the time at which the
    negative clump leaves the exact law move with the grid? By the record's dispersion, the growth rate of negative charge
    rises with k. These runs feed no word.
    - The nth32 run (started before the guard of item 20) crawled for 14 minutes at 38.6 T and was stopped. Its printed
      record is kept as `mbf10_dyn_PAL4_canonical_COF_Rlaw_MS_nth32_STOPPED.out`; there is no JSON.
    - The nth64 run crawled for 9 minutes after its clump at 28.67 T. Its steps stayed above the guard's line, and it
      had not reached the next diagnostic. It was stopped; its printed record is kept as
      `mbf10_dyn_PAL4_canonical_COF_Rlaw_MS_nth64_STOPPED.out`, with no JSON. Both records hold what the check needs:
      the clump time, and the state at the last diagnostic before it.
17. **The wide binary's regularised S-COF (information).** Run with the stop rule off (MBF10_STOPREG=0), planned for
    1.64 T (one t_f of mine). The guard of item 20 ended it at 0.365 T. Its start is not a state of the exact law
    (item 1), so it feeds no word.
18. **Stability and words on a record shorter than 10 t_f (after numbers).**
    - The S-COF runs leave the exact law at 0.3 to 0.9 t_f, so A3's 10 t_f is not reached. The S-COF words therefore read
      NOT EVALUABLE; the state just before t_reg is given.
    - The stability class compares p1 with the unperturbed run only up to the first t_reg of the two.
    - A met growth line (a change beyond max(0.1, initial)) is an event: later behaviour cannot undo it. So UNSTABLE is
      given when it is met on that stretch. STABLE and MARGINAL need the full run and read NOT EVALUABLE.
    - f_rel at the graded radius is shown beside R/2 and R as information; the frozen rule reads R/2 and R.
19. **Where the exact law loses its Xi, and an eps check (information, after numbers).**
    - From 08:20 every diagnostic also records the largest x now, its place, and the charge in cells with x > 1e3.
      Runs started before then lack it.
    - Pal 4 canonical S-SLOW MS crosses x > 1e3 at 116 T (3.0 t_f), while f_EFE(r_h) is still 1.02. It falls below
      0.5 only at 300 T. So it was rerun with eps = 1e-3 (env MBF10_EPS, tag eps1e-3). Question: does the stripping
      depend on the regularisation? The Pal 4 canonical S-COF MS was rerun the same way, for the record after its
      threshold.
    - That S-COF rerun crawled after its threshold (30.08 T) and was stopped at 32.2 T. Its printed record is kept as
      `mbf10_dyn_PAL4_canonical_COF_Rlaw_MS_eps1e-3_STOPPED.out`, with no JSON.
20. **Step-collapse guard (after numbers).**
    - The first Pal 4 alt S-COF SS-HJ (r_t,law) run stalled for 16 minutes after its diagnostic at 33.14 T. At that
      diagnostic the largest x was still 1.4, so the x threshold never fired. It was stopped (log kept untracked) and
      rerun.
    - From 08:25, a run ends where 3000 steps in a row fall below 1e-4 of the step cap. That time counts as t_reg, and
      a last diagnostic is written there. From 08:41 the guard is on also with MBF10_STOPREG=0.
