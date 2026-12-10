# MUT1 departures (append-only; each entry committed alone before it is used)

## D1 (written after three smoke runs of the code, before the main run; the smoke numbers below WERE seen)

**What was seen.** Three smoke runs (`--smoke`: one GA run, population 16, 3 generations per footing; the first two
stopped on code errors in K1). Every grader control passed (bins, S4, EXT, Solver, charge stacks at A = 0, K0 members,
AQUAL, a0 x 10 MUTATE). K1 failed on both footings (recovered within 2.02 % / 9.14 % against the 2 % line, at the
smaller K1 budget the first code used). **The third smoke run read BEATS FORM B (carried) on both footings**: members
found during K1's exploration, form B's carrier and rules with a field switch at g* = 1e-10, an erf body-length screen
(L = 11.74 kAU, w = 1.23, gamma = 0) where g_e >= g*, and a step of 25-58 pc below; 11 / 4 / 2 / 0 (G2 passes:
canonical bins chi2 6.87, S4 1.1706, EXT 1.1722, G1 0.80 x Park; alt bins 9.30, S4 1.2250, EXT 1.2084, G1 0.91 x Park).
The main run is therefore NOT blind to this member. The smoke outputs are kept locally (`mut1_smoke.json/.out`,
`run_smoke.log`), are not a result, and are disclosed here.

Points the criteria left open, fixed as the code does them (none moves a line or a grader):

1. **Solver patch.** The member's S multiplies both the radial and the tangential phantom forcing at every node of
   CW1's Solver (CQ1's step is the special case; the control shows the two agree to 0.0 relative).
2. **Field-switch test.** "S_hi >= S_lo everywhere" is checked to an absolute 1e-12 in S on a 1e-3 AU-1 kpc grid for
   masses 1, 1.5, 3e4, 1e7, 1e9, 1e11 Msun; ASG1's gradient-key test is applied in its increasing direction (the
   screen loosens as the field rises), which is the direction the criterion requires.
3. **Steps** in the jet engine and in the Gf test are graded by ASG1's own logistic limits (widths 0.01 and 0.003).
4. **comp feasibility** (A Bmax <= 1) is decided when a member's shape is first graded at the card; an infeasible
   member is counted as stopped at (ii).
5. **G13a** uses ZN4's two h cells for both footings (the cluster stack is footing-free in MASTER_CHARGE; the record's
   ZN4 cells are per h).
6. **G2 cost order.** S4 is fitted only when the bins chi2 is within 3x its line, EXT only when S4 is within 3x its
   band; otherwise the distance is recorded as 99. This changes no word (a member failing the bins cannot pass G2) and
   keeps the 1.5x-3x ladder fully informed.
7. **Pal 4 radii** are r from the radius where a 3e4 Msun point mass has tide 1.660e-28 s^-2 (the top of ALT1's band)
   to L*_95.
8. **K1 budget:** population 100, 60 generations (inside one run's frozen budget of 200 x 60); K1's line (2 %) is
   unchanged.
9. **Wall guard:** each footing's evolutionary runs stop at 3.5 h of wall time (the frozen 10 h budget split over two
   footings plus the null populations); the number of runs completed is reported.
10. **Origin tagging:** every member is tagged with the stage that first evaluated it (controls, K1, GA run n, null);
    words are taken over every member the lane evaluated on a footing, and beating members are listed by origin.
11. **Verify a win.** Any beating member is re-graded from a fresh process (`mut1_regrade.py`), which re-runs every
    grader control, and its G1 is cross-checked against RGT1's kernel (MASTER_SCREEN's G1 kernel, template term) for
    gamma = 0 members, where S(r) maps exactly onto S(T) for the Sun. A disagreement is reported, never averaged.

## D2 (written while the main run was paused by its watchdog; only the main run's control lines had been printed, all ok)

The main run started 20:22 UTC with free disk 89 GB (disk line 84 GB). By 20:24 free disk had fallen to 83 GB and by
about 20:55 to **37 GB**, where it has stayed. The drop is not this lane's: MUT1 writes a few MB (its folder and its
charge cache), and a concurrent lane's working folder (MECH_SYNTH) is under 10 MB; the consumer was not identified.
The frozen line (free at start minus 5 GB) cannot recover, so it is reset the same way: **free disk now 37 GB, line
32 GB**, read with `df -g /`. The memory and swap lines are unchanged. The paused process is resumed with SIGCONT and
a new watchdog (`watch_pid.sh`) attached to the same process id; nothing in the run is restarted or changed.

## D3 (written while the main run was paused again; only control lines printed, all ok)

Free disk kept falling below the D2 line (31 GB at 21:25 UTC, 30 GB after). The consumer is a separate, bounded lane
(a CASA reduction of radio visibilities whose work folder swings by several GB as it writes temporary files). On the
parent session's instruction the free-disk line is lowered to **15 GB**. This is the free-disk line only: memory and
swap lines, the search, every grader and every word are unchanged. The D2 watchdog is stopped and `watch_pid.sh` is
re-attached to the same process id with line 15 GB.

## D4 (watchdog stall; written before any word was read; the run had printed only generation lines)

At 00:04 UTC the D3 watchdog paused the run because swap used had grown by more than 2 GB over its value at attach
(4613 MB -> 6577 MB, pressure from outside the lane while free memory fell to 17 %). Swap used does not shrink when
pressure ends (10.3 GB at 01:34 UTC, with free memory back at 80 %), so that line could never clear and the run sat
stopped for about 1.5 h. Fix: the watchdog is restarted with its swap baseline taken anew (the same +2 GB growth rule
from the new baseline; memory line 20 % and disk line 15 GB unchanged), and it now stops and resumes the child
`caffeinate` together with the search process. Nothing graded changes.

**Wall guard:** the per-footing wall line (3.5 h) is read from the clock, so stopped time counts against it. The
canonical footing's line falls at about 17,500 s after the job start; the stall ran from about 13,300 s to 18,500 s, so
on resume the canonical footing ends after its current generation (run 2 at generation 40+ of 60): **canonical = 1
full run + 1 partial run of the 4 planned**. The alt footing and the null populations start fresh with their own
clocks. The record states runs completed per footing; the shortfall weakens a NO MEMBER BEATS reading, not a beating
member's grade.

## D5 (second swap stall; watchdog only, nothing graded changes)

The D4 watchdog paused the run again at 02:26:42 UTC on swap growth (12,889 MB); swap used never shrinks, so it could
not resume. On the parent session's instruction the memory and swap conditions are dropped: `watch_disk.sh` pauses
the job and its children while free disk < 15 GB and resumes when free disk > 20 GB, nothing else. The stall again
counts against the wall guard of whichever footing was running (the record states runs completed per footing).

## D6 (after the main run's words and the fresh-process regrade were seen)

K-MUTATE on the lane's best member is run by `mut1_mutate_best.py` on the stored best member of each footing (a0 x 10
for the member, graders at the record's a0), the same check the `--mutate` branch of `mut1_search.py` makes at its
end. The `--mutate` branch would re-run the whole search (about 9 h) only to reach that one evaluation; it is not run.
K-MUTATE on form B already ran inside the main run (BITES, both footings).
