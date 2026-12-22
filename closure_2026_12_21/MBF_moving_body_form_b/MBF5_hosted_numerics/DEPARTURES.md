# MBF5 departures (from the hosted addendum, the main frozen file and this lane's CANDIDATES.md)

Each item says what was done instead and why. None is hidden in a number.

1. **Scaled units.** Every run is in G = M = a0 = 1 (length r_M, speed v_M, time r_M / v_M). A footing enters only
   through x_e, W, rho_G r_M^3 / M and the graded r / r_M (`mbf5_systems.out`). The Sun and the wide binary share the
   effect (ii) runs (run name `pt_g1778` / `pt_g232`), which carry the union of their graded radii; with no stream the
   two differ only in rho_G (3.3e-7 against 4.0e-7 M / r_M^3), which enters nothing at that level.
2. **Tides missing.** The host field is uniform over the box. Tides at pericentre are not included for any system.
3. **Perpendicular case.** Axisymmetry forces g_ext parallel to w_rel. Both parallel signs were run (sign +1: the body
   accelerates along its motion; -1: against it). The circular-orbit case is given only as the bracket between them.
   No 3-D run.
4. **Body acceleration fixed at g_ext** (H2's wording: the host's pull on the baryons). The back-reaction of the
   lagging charge on the baryons is tried as two variants (item 21) on the point mass and, for "selfb", on Pal 3,
   Pal 4, Draco and Segue 1 (canonical, effect (ii), multi-stream).
5. **Rigid held core** (MBF3 DEPARTURES 2). Inside r_in the held charge is a point charge carried with the body, never
   released. r_in = 0.3 r_M for the point masses (2.4 / 2.9 kAU for the Sun / wide binary on the canonical footing),
   0.05 a for the Plummer bodies (a = r_h). Consequence, found in the runs: for the point masses in free fall, the pull
   still present at 5-30 kAU after the charge drains is almost entirely the core's own charge (0.083 M against 0.088 M
   implied at 30 kAU, canonical), so those f values are UPPER bounds that fall with r_in (scan r_in = 0.1, 0.15, 0.2,
   0.3, 0.45 in `mbf5_aggregate.out`). For the Plummer bodies the core holds 0.002-0.005 M and does not matter.
6. **Single-stream with the stream: core made pass-through** (decided after the first runs). With the reflecting core
   of MBF3, the swept charge piles up on the core's upstream face and the hold equation loses its solution (Newton
   fails) at 0.5-0.9 t_M for the Sun and the wide binary and at 0.8-7 t_M for the clusters, before the front reaches the
   graded radii; f at that time is 0.85-1.5. These runs are kept as a variant and listed with their times. The graded
   single-stream runs with a stream use `--core pass`: charge that reaches the core is removed (it would pass the body
   and leave downstream, since the single-clock capture radius 2GM/w^2 = 2 r_M / W^2 is 4e-6 to 5e-3 r_M, far inside
   the core). The core keeps its own held charge, so f there is again an upper bound.
7. **Spurious charge of the uniform field on the log-spherical grid.** The discrete Laplacian of the linear host
   potential is not exactly zero on the (r, theta) stencil, so the discrete S-EFE held state carries a signed charge of
   about +-1500 M in the 2000 r_M box (net 0.27 M for the Sun's x_e; C1z holds to 2e-15, so it is part of the discrete
   held state). In free fall it leaves the box with the rest of the unheld charge; this shows as the large "own charge
   in box" numbers of the multi-stream runs. Its effect on the graded f is checked by resolution (lo, xlo, hi) and box
   (2000, 4000 r_M): the direction-averaged f is stable to the amounts printed; the along / against values carry
   errors of order 1e-2 x_e and are not graded.
8. **Multi-stream with the stream.**
   - For the Sun (canonical, W = 688) it was run for 3 t_M only: the CFL step is set by the stream crossing the
     smallest cells.
   - For Pal 4 (both footings, both signs and effect (i) alone) it was run to 60 t_M.
   - For the other systems it was not run (cut for load).
   - In the multi-stream reading the host stream is uniform, passive and of density 1e-7 to 3e-6 M / r_M^3. In both
     runs that exist it matched effect (ii) to <= 0.001, and effect (i) alone left f = 1 to <= 5e-4.
   - So the MS words of the other systems rest on their effect (ii) run plus that identity.
9. **Times.** Runs stop at:
   - 30 t_M for the point masses;
   - 60 t_M for the Plummer bodies (effect (ii) and multi-stream);
   - 12 t_M for single-stream with a stream, sign +1, Plummer bodies;
   - 1.5 t_M for single-stream with a stream, sign +1, Sun and wide binary;
   - for sign -1: 60 t_M (Plummer bodies) and 4 t_M (Sun and wide binary), run after the first 12 / 1.5 t_M ones were
     still moving (tag "long"; those replace the short ones in the tables).

   10 Gyr is 1e3-1e5 t_M. The settled state is used for "after 10 Gyr" (H5c), and t_f is printed. There is no orbit
   integration. The clusters' pericentre is a bracket: the multi-stream effect (ii) run repeated at x_e(pericentre)
   (PAL1 convention).
10. **Resolution.** The named-system runs are at the coarse grid xlo (dln r = 0.12, 24 theta cells); the controls H-C1
    and H-C2 at lo (0.08, 32); convergence lo / xlo / hi (0.053, 48) and the doubled box on the point mass and Pal 4.
11. **Starts.** S-EFE is graded. S-ISO was run for H-C2 and effect (ii) (H-C2b) only, not with the stream.
12. **Single-stream starting velocity** with a stream: MBF3's smooth irrotational profile v = grad(-W z S(r)),
    S = r^2/(r^2 + r_eq^2), r_eq where the direction-averaged |held charge| falls to rho_G (MBF3 DEPARTURES 6). A choice;
    it sets when the front arrives, not where it ends.
13. **Uniform host charge removed from the sources** (Jeans swindle, as MBF3 for the cosmic charge).
14. **mu_K = 0.1 per Mpc.** Static solves for two systems and two dynamic runs (point mass, Pal 4). The static control
    line written in `mbf5_controls.py` (change of the static extra pull < 1e-6) FAILS for Draco: 1.4e-4 absolute on an
    extra pull of 6.5 times Newton (2e-5 relative; scaled mu_K r_out = 6e-3). The line was drawn too tight before the
    number; it is left failing and reported. P9 is NOT EVALUABLE (no static hosted law there; not attempted).
15. **H5d, H5e, H5f** (class-median dwarf misfit, the L* word, the survivor table) are left to MBF4 and the lead; this
    lane gives f_EFE, f_iso and the implied dispersion ratio sqrt(g / g_static) at r_h for Draco and Segue 1.
16. **Solar System, 1-200 AU.** Inside the rigid core for the Sun (0.3 r_M = 2.4 kAU). Not resolved; an estimate from
    the resolved radii and the core-size scan is given and labelled as such.
17. **Job list extended after the first numbers** (flagged as checks, not graded set-up): the pass-through core group
    (item 6), the core-size scan (item 5), H-C2 checks of the S-ISO DIFFERS (box, resolution, longer time), the
    smallest cores for the Solar System (0.05 and 0.02 r_M), and the "selfb" back-reaction (item 21). The job list was
    also cut for load (item 18): the bracket sign -1 and effect (i) alone in single-stream were kept for fewer
    systems, multi-stream with the stream was kept for Pal 4 (both footings) and the Sun (canonical, 3 t_M), the
    30 km/s wide-binary sensitivity for the canonical footing only.
18. **Load.** The machine ran at load 30-45 on 16 cores from other sessions. MBF5 used at most 6 single-threaded
    workers (nice -n 10, OMP_NUM_THREADS=1), each under 1 GB; per-run wall cap 2400-3000 s.
19. **MBF6 (blind lane) not compared here**: its numbers were not seen by this lane; the lead compares.
20. **Charge from upstream falling past the body.** In free fall the held charge far upstream in the box falls past
    the body too (at r = 2000 r_M it takes about 46 t_M). Beyond about 50 r_M (point mass) or 100 r_M (Pal 4) this
    raises f above the settled value during the runs. r_s is therefore read only out to five times the largest graded
    radius; the graded radii (at most 4 r_M for the point masses, 2 r_h for the clusters) are settled and the box
    doubling changes them by <= 0.002. For Pal 14 at its pericentre field (x_e 2.69 / 2.32) the infalling charge
    collects in the rigid core (core charge up 30-fold over 42-50 t_M) and raises f from the drained 0.07 back to
    0.9-1.0 before the hold solve is lost; that rise is not read as a result.
21. **Back-reaction variants.** "self" sets a_body = g_ext + the Newtonian pull of the box charge at the body's
    centre. For an extended body this is not the force on the baryons: at t = 0 it already gave Pal 4 a pull of 0.059
    (64 per cent of g_ext) from its own static held charge, which a static AQUAL body does not feel (Bekenstein-Milgrom
    momentum theorem); its Pal 4 result (f 0.92 / 0.63, the body sloshing in its halo, not settled) is kept as a
    record of that error, not as a reading. "selfb" (added after) uses the baryon-weighted mean of -d_z phi minus its
    t = 0 value: that static value is g_ext + 0.0006 for Pal 4 and g_ext + 0.0005 for Draco, so the static self-pull is
    zero to 0.7 per cent of g_ext, as the theorem requires. "selfb" is the variant reported.
22. **Smallest core.** The run with r_in = 0.02 r_M (159 AU canonical) lost the hold solve ("factor exactly
    singular") at t = 1.05 t_M (0.12 Myr), before the region inside 800 AU had changed (f 1.000-0.997 there). The
    0.05 r_M run (398 AU) was stopped at its planned 3 t_M, not settled.
23. **Runs stopped by hand for load:** Segue 1 single-stream sticky with the reflecting core (both footings; variant;
    stopped after 23 / 21 min wall, no output). Runs still going at the cut-off time are listed in RESULT section 11
    with their last state.
24. **Run files compacted before commit.** In `runs/*.json` the time series and the fine-radius profiles are rounded to
    6 significant digits and the files are written without indentation; `final` and `static` are kept in full (H-C1's
    5e-11 comparison uses them). The aggregate was rerun on the compacted files and its tables are unchanged. Logs and
    no arrays are committed.
