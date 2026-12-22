# MBF8 departures from CANDIDATES.md and from the circular addendum

Every change made after CANDIDATES.md was committed (0ebc3ed418), with the reason. No frozen line of the addendum was
changed. Information only; nothing is adopted; no gate word moves.

## Changes to the method, made before any production run

1. **Single-clock continuity is second order (MUSCL, minmod limiter), not first-order upwind.** CANDIDATES section 3
   froze first-order upwind. On test runs (wide binary, canonical, plunge, 0.4 t_est) the first-order scheme left the
   single clock about 0.1 to 0.15 lower in f than the many streams near the held core, while the charge's own
   velocities agreed away from it. The cause was numerical diffusion over a length of order the charge's displacement.
   With MUSCL the gap at 0.4 t_est fell to about 0.04 at 10 kAU (MS 0.892, SS 0.849); the single clock is still the
   lower one there (the charge in a single clock cannot cross itself, so the inner charge cannot fall in past the
   outer charge in the way the streams do).
2. **Many-stream absorption by the held core is by cell, not by radius.** A tracer is absorbed when it enters a cell
   of the held core, so both readings use the same staircase surface for the core. CANDIDATES said "mobile charge
   that reaches r < r_c is absorbed".
3. **The single clock is evolved inside the held core too** (the core holds its density and absorbs what flows into
   it, but its clock is not pinned). Pinning the clock made false velocity jumps at the core's surface.
4. **Time step 0.8 / omega_p,max, not 0.5 / omega_p,max**, plus t_est / 40 and, for the many streams, half a local cell
   per step. 0.8 is inside the leapfrog's stability limit of 2. One run at 0.5 checks it (DT05): f moves by at most
   0.016 (0.012 at 10 kAU) over 2.5 t_est and by 0.004 or less at the end (RESULT section 5).
5. **Solver tolerances.** Hold and V solves to a relative residual of 1e-6 (tests at 1e-6, 1e-7 and 1e-9 agreed to
   0.002 in f at 0.5 t_est). The multigrid preconditioner converges slowly on the stretched grid (factor about 0.6
   per cycle against 0.1 on a uniform grid); GMRES carries it. This costs time, not accuracy.
6. **When the hold equation has no solution**, the step keeps the previous fields and counts the step
   (`hold_unsolvable_steps` in each JSON). The hold flux (1 - mu) |grad Xi| is below a0 everywhere, so a charge
   piled too densely has no held solution. This happens in the mutation twins (the charge falls into the body), for
   one or two steps while the host stream's shock crosses the body in the single clock, and for one step in the wide
   binary's alt plunge (MS). In the first version a failed step was followed by steps that started from a stale,
   extrapolated guess with only 3 Newton iterations, so a run could not leave a failed stretch (seen in the first
   rerun of the circular stream run: fields frozen after the sweep). From the second rerun of that run on, a failed
   step is retried from the body's linearised far field, and the next step does not extrapolate. Every stream-on run
   in this RESULT ran with this rule. The runs that started earlier (C-C3, the wide binary's circular MS and SS stream
   off on both footings, Pal 4's canonical MS plunge) had no failed step, so the rule did not act in them; the wide
   binary's mutation twin ran with the old rule (it is meant to fail).

## Changes made during the production runs

7. **Single clock with the host stream: the outflow boundary was wrong in the first run, and the stream's clock
   constant was wrong.** In the first circular run with the stream (wide binary, canonical) the clock's ghost cells
   on the outflow and side faces copied the inner value (zero gradient). That stopped the stream at the far face, so
   the charge piled up there (net inflow grew steadily) and a false shock ran back into the box. The constant C(t) of
   the stream's clock at the inflow face also had the wrong sign on the |u|^2 part. Both were fixed (linear
   extrapolation of the clock on the outflow and side faces; C(t) = -Int |u + w e|^2/2 dt exactly), the run was
   stopped and run again. Runs with the stream off use the old ghost rule, which is right for them (the far charge
   moves with the drift), so they were not rerun. Every result with the stream on in RESULT.md comes from the fixed code.
8. **Mutation twin of C-C3, wide binary.** Without +grad Xi the charge falls into the body and piles into a clump whose
   oscillation frequency rises without bound; the first twin's step fell to 1e-6 t_M and it stalled at 0.054 t_est
   (f_EFE 1.017 / 1.001 / 1.000, hold equation unsolvable). It was stopped. The twin was run again with a floor on the
   step, t_est / 150, over 0.6 t_est (the floor does not resolve the clump's oscillation; the twin is meant to fail,
   and its failure is read from f and from the hold solve). A Pal 4 twin was added.

9. **Stops.** (a) A run whose step collapses (below 1e-4 t_est for 20 steps) stops and writes what it has
   (`stalled` in the JSON); this ended the Pal 4 mutation twin at 0.35 t_est. (b) With a held core f_EFE cannot fall
   below the core's share, so the frozen "gone" (f_EFE < 0.05) never happens at the wide binary. The physical circular
   wide-binary runs ran the full 6.5 t_est (6.3 to 8.4 plunge t_f). The wide-binary plunge runs (MS and SS stream off)
   and the checks (finer grid, doubled box, smaller core, time step, mirror, MS with the stream) stop when f_EFE is
   within 0.02 of the core's share at every graded radius and settled over t_est (`stop_at_floor`), or at 2 to 2.5
   t_est. Their comparisons use common times.
10. **The C-C4 mirror at N = 6 is at Pal 4**, paired with the boost (which is Pal 4 in this lane's brief), not at the
   wide binary. The physical-rate mirror is at the wide binary as frozen.
11. **The smaller core (0.15 r_M) runs on the finer grid** with the standard core also on the finer grid, as CANDIDATES
   says; both stop at 2 t_est.
12. **Bookkeeping.** When the queue runner was restarted (to add the mutation twins and to fix the stream runs), it
   started a second copy of the running circular MS run (wide binary, canonical) for 12 seconds; the copy was stopped.
   It truncated that run's log, not its JSON. The runner now skips runs that are alive. The run list was also
   reordered once (long convergence runs earlier) and the check runs shortened to 2 to 2.5 t_est (item 9), so that
   the whole list fit the budget.

## What C2 asks for that this lane does not do

13. **Switch T (the host field's gradient across the box) is off**: the host field is uniform. The body's baryons are
   rigid.
14. **Boost scan**: only N = 6, Pal 4, canonical, MS, and its mirror, as in this lane's brief. N = 20 and 2, the wide
   binary, SS with the stream off and T on are not run.
15. **Convergence**: the grid is Cartesian with no angular truncation, so the "angular resolution" of C2 is the same
   refinement as the radial one (the finer grid refines all three directions).
16. **Pal 3 and Draco** (C3) are not in this lane's brief and were not run.
17. **Orbital periods**: at the physical rate a run covers a small part of an orbit (Omega t_est about 0.003 for the
   wide binary, about 0.02 for Pal 4), as C2 states.
18. **Single clock with the stream: the start is the frozen one** (the box's charge at rest, the host's charge entering
   through one face). Its t_f is the time the stream's front needs to cross half the box at about w/2, so it is an
   upper bound on the stripping time with the stream on (RESULT section 2). No start with the stream already filling
   the box was run.
