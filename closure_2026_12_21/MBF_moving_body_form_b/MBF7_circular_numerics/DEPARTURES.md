# MBF7 departures (from the circular addendum and this lane's CANDIDATES.md)

Each item says what was done instead and why. None is hidden in a number. No frozen line of
`../FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md` was changed; the words are applied as written there.

1. **Velocity carrier changed before any graded run (nphi > 1).** CANDIDATES section 2 planned the velocity in
   cylindrical components about the polar axis (v_x, v_varpi, v_varphi) with the curvature terms as an exact rotation.
   Two kinematic identity tests of that carrier, run before any graded run, failed:
   - a uniform stream across the polar axis (along y; no force, Omega = 0) was not kept: after 20 t_M,
     max abs(v - U) = 0.79 U at r ~ 2 (nphi 8) and 0.46 U (nphi 16): first-order upwinding of v_varpi and v_varphi
     over 45-degree cells;
   - charge at rest in the body's non-rotating frame, seen from the co-rotating grid (rigid rotation about z, C and K
     on), after one turn had a spurious radial speed of 0.32 Omega r and shells holding 0.38-0.44 of their charge;
     an isolated body (x_e = 0, push off) rotated at Omega = 0.52 for 12 t_M fell to f_EFE = 0.79 at r = 2.05 r_M.
   The carrier used instead (`FluidCart` in `mbf7_core.py`): the velocity relative to the body centre in the
   non-rotating frame, u = v + Omega z x x, in Cartesian components of the rotating basis, obeying
   du/dt + (v . grad) u = F - Omega z x u with v = u - Omega z x x the velocity through the co-rotating grid. This is
   the same equation as Dv/Dt = F + C + K with C and K both on (it is used only where both are on, or Omega = 0);
   the centrifugal and Coriolis terms are then carried exactly. Continuity uses the exact vector area of each face
   (integral of n dA), which closes every cell to 7e-16, so a uniform flow has zero discrete divergence. Results of the
   same tests with it: rigid rotation keeps u = 0 to 1e-14 for three turns; a uniform stream is kept to 1e-16 with the
   density exactly uniform (largest value 1 + 3e-15); in rigid rotation the shells keep 0.9889 (nphi 8) / 0.9977
   (nphi 16) of their charge after three turns (the face-averaged velocity's residual radial leak) and the angular
   redistribution inside a shell is 2 / 0.5 per cent. With the push alone (rotation off) the new carrier at nphi 8
   gives Pal 4 canonical f_EFE = 0.7772 / 0.8561 at t = 8 against 0.7781 / 0.8559 for the nphi = 1 axisymmetric code.
   Before the change, two timing runs with the old carrier were looked at: the wide binary canonical at the physical
   rate to 4 t_M (f_EFE 0.411 / 0.238 / 0.239 at 5 / 10 / 20 kAU, the plunge's values) and Pal 4 to 8 t_M. The change
   was made because of the identity tests, not those numbers, and no graded run used the old carrier. At nphi = 1
   (the C-C1 runs that reproduce MBF5's axisymmetric problem) the planned cylindrical carrier is kept.
2. **GMRES preconditioner refreshed.** The hold solve refactors its preconditioner when GMRES needs more than 12 inner
   iterations (speed only; no tolerance changed). The stage order of CANDIDATES (chord, then GMRES Newton steps, then
   Newton from where GMRES stopped) turned out to lose the hold solve in two runs where MBF5's plain Newton does not
   (RESULT section 4; item 8).
3. **Push analytic.** The push is applied as the exact uniform force g_ext x-hat (CANDIDATES), not as MBF5's potential
   term. With the potential form, the nphi = 1 code reproduces MBF5's stored Pal 4 canonical series to every printed
   digit (t = 2, 4, 6, 8: 1.00113 / 0.996965, 0.98884 / 0.982846, 0.92545 / 0.942818, 0.779584 / 0.8563); the analytic
   form differs from it by 0.0015 at t = 8.
4. **Mutation outputs** are named `runs/*_MUTATE1.json` (CANDIDATES wrote `*_MUTATE.*`).
5. **Load.** The machine ran at a load of 80-250 on 16 cores throughout, so each single-threaded run (niced) got 4-60
   per cent of a core. The batch driver (`mbf7_batch.py`) was restarted several times to reorder the queue, to shorten
   runs not yet started and to leave out jobs (`--skip`); no run's settings were changed after it started (`logs/` is
   not committed). The order became: controls and physical runs, SS with both effects, C-C1 at nphi = 1, C-C2, C-C4,
   the MS run with the stream, convergence, then the boost scan.
6. **Run lengths shorter than planned** (all listed with their lengths in `mbf7_aggregate.out`):
   - wide binary, effect (ii), physical rate: 20 t_M, not MBF5's 30 t_M (CANDIDATES: "where the budget allows"); that
     is 10 (canonical) and 6.7 (alt) plunge t_f, and f_EFE moved by 0.0000 over the last plunge t_f;
   - wide binary, SS with both effects: 1.5 t_M planned, not CANDIDATES' 3 t_M; both footings lost the hold solve
     before 1 t_M, so the length did not bind;
   - C-C2 for the wide binary: 6 t_M, not the physical run's 20 t_M (Pal 4 and Draco: 40 t_M, longer than their
     physical runs of 36 and 39 t_M);
   - C-C4: 6 t_M at the physical rate; 12 t_M (one P_b) at N = 6;
   - convergence: 6 t_M for the wide binary (3 plunge t_f; f_EFE is settled by then), 40 t_M planned for Pal 4,
     compared with production at the same time; Pal 4 at nphi = 16 stopped when gone (36 t_M). Pal 4 "lo" was not
     completed: the first try got 9-18 per cent of a core and reached no full t_M in 24 minutes; it was stopped by hand
     and restarted with a 40-minute wall cap, then stopped by hand again after 11 minutes (still before 1 t_M), since a
     comparison before the strip would test nothing. Neither try wrote a JSON;
   - boost scan (3 P_b asked, "or until gone"): wide binary N = 6 stopped by its 90-minute wall cap at 20.25 t_M
     (1.69 P_b); Pal 4 N = 2 by the wall cap at 31 t_M (1.29 P_b, not settled); wide binary N = 2 stopped by hand at
     5.5 t_M (1.4 P_b) to free its slot, its printed history kept in `stopped_logs/WB_canonical_boostN2.txt` (no
     JSON); wide binary N = 20 not run (its rate lies between the physical rate and N = 6, both of which give the
     plunge's share); Pal 4 N = 6 and N = 20 stopped when gone and settled (0.44 and 0.14 P_b), as allowed;
   - MS with the stream (wide binary canonical): 1 t_M (CANDIDATES gave no length; the stream sets a step of about
     1e-5 t_M, and the run took 37 minutes); it is compared with effect (ii) at the same times, not graded on its own
     (f_EFE was still falling at its end, 0.71 / 0.63 / 0.87).
7. **Core scan not run** (the last item of CANDIDATES' priority list).
8. **Checks added after the first SS results** (information only; they change no word): the Pal 4 canonical SS run
   with both effects was repeated with 200 hold iterations in place of 25 (JSON in `runs/`, tag `_holdit200`) and at
   nphi = 16. The nphi = 16 run was stopped by hand at 5 t_M, after it had passed the time at which the production run
   lost the hold solve; its printed history is in `stopped_logs/Pal4_canonical_SS_circ_np16_holdcheck.txt` (no JSON).
   After the losses were seen, an option `--retry 1` was added to `mbf7_core.py` / `mbf7_run.py`: where the hold solve
   fails, MBF5's plain Newton is tried from the previous step's solution (50 iterations). It changes nothing before the
   first failure (checked: identical series). Four runs used it (tag `_retry`): the nphi = 1 C-C1 run of the wide
   binary canonical SS with the stream, and the three production SS runs with both effects that lost the hold solve.
   The words of RESULT section 1 come from the production runs, as the frozen rule says; the checks are reported
   beside them.
9. **Per-system word with several graded radii.** STRIPPED was applied as f_EFE < 0.5 at every graded radius of the
   system (the stricter reading of C5's "at the graded radius"); this was coded in `mbf7_aggregate.py` before any SS
   result with the stream was seen. With the 10 kAU point alone, the wide binary's two SS runs with both effects would
   read STRIPPED at the moment the hold solve was lost (0.493 canonical, 0.498 alt: below 0.5 by less than 0.01, still
   falling, not settled); with every graded radius they are NOT EVALUABLE (0.58-0.66 at 5 and 20 kAU).
