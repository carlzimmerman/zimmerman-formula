# MBF6 hosted blind: departures from CANDIDATES.md and modelling choices

Information only; moves no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

1. **Law regularisation.** The hold flux of the exact simple law, (1 - mu) |grad Xi| = a0 x/(1 + x), is capped at a0;
   a charge that is too concentrated has no Xi. All solves use k_hold = (1 + eps x)/(1 + x), eps = 1e-4, and
   k_aqual = 1 - k_hold, so the discrete held state stays exact. The change to the law is eps x^2/(1 + x) of a0 in the
   hold flux: at most 0.3 % at x = 30 (the core edge of the wide binary), 1e-6 or less at Pal 4's r_h. Cells where
   x reached thousands (charge passing very close to a body's centre) are where the regularisation acts; the runs
   report the largest x reached (`max_x`).
2. **MS reading made precise.** One Xi is solved from the summed charge of all streams and every stream feels it
   (charge in the shared potential V = phi - Xi). The other reading of "streams pass through each other" (each stream
   with its own Xi and its own hold equation) was not run.
3. **SS on the particle mesh is approximate.** A cell is called multi-stream when its particles' velocity spread
   exceeds 0.3 sqrt(g r) (g = max(g_N, g_ext)); its particles then get one velocity, (v_min + v_max)/2 (SS-HJ,
   mass-blind) or the |q|-weighted mean (SS-sticky bracket). The threshold is a choice; no second threshold was run.
   SS-HJ with the host stream was not run on the mesh (the stream speed is 300 to 600 times the body's internal speeds
   and would need about 1e5 times more steps); it is done by Hopf-Lax and the 1D Godunov check `mbf6_ss_hj.py`.
4. **Held core.** Charge inside r_fz moves rigidly with the body (wide binary r_fz = 0.2 r_M = 2.0 / 1.8 kAU
   canonical / alt; Pal 4 0.05 r_M). The 2 kAU radius of the wide binary therefore sits on the core edge and its f is
   mostly assumed, not computed. Mobile charge that falls inside 0.75 r_fz joins the core (charge conserved, added to
   the inertia, its momentum dropped; amount reported as `q_absorbed_into_core`). r_fz was not varied (time).
5. **Body's fall.** A = (g_ext + change of the non-core charge's Newtonian pull on the baryons) / (1 + q_core). The
   pull of all charge on the baryons at t = 0 (zero by the Bekenstein-Milgrom momentum theorem of the held state) is
   printed in each `.out` (2e-3 a0 for the wide binary, 4e-5 a0 for Pal 4) and subtracted. Forces of the mobile charge on the core other
   than through the baryons are left out.
6. **Ram bracket.** In the SS-sticky run with the stream, the host stream's momentum flux rho_G w^2 is shared over each
   column of charge (|q| column density, cylindrical bins), capped at 100 max(x_e, 1) a0 for nearly empty columns
   (stray charge in such columns is blown off the grid; that is visible as a falling particle count). The stream's
   own charge that sticks (mass loading) is not added; its size is in `mbf6_analytic.out`.
7. **Grid.** r from 0.01 r_M to 1000 r_M (wide binary) / 2000 r_M (Pal 4), 20 cells per decade, 48 in theta; outer
   values held at the static held solution (linear-EFE far field) also after charge leaves. 3 x 3 rings per cell,
   CIC; the CIC smoothing of the initial state is a frozen, net-zero correction so that the start is exactly held.
8. **Pal 4's baryons:** a Plummer sphere with r_h = 15.9 pc as its 3D half-mass radius.
9. **rho_G:** from the stated Milky Way model of `mbf6_mw_rho.py`, QUMOND form of the phantom density, in the disc
   plane for the wide binary. It enters only the ram bracket and the analytic bounds.
10. **g_ext** is taken as the actual field |grad Xi_host| at the body (x_e = g_ext / a0), not a Newtonian field.
11. **Geometry:** only g_ext parallel to w (axisymmetric). The perpendicular case was not computed; RESULT.md says
    what it would need.
12. **ISO start:** the isolated held charge, spherical, cut at r = 10 r_M; run on the held control and in free fall for
    the canonical footing only (time).
13. **Spans:** wide binary free fall (MS) 10 T (1.25 Myr canonical, 1.09 Myr alt); the wide binary's SS-HJ free fall
    and SS-sticky stream runs only 6 T (0.75 / 0.65 Myr, time); Pal 4 30 T (37.7 / 32.7 Myr), and the Pal 4 MS free
    fall also 100 T (126 / 109 Myr) as a `long` run. The host field's
    direction is fixed (no orbit). mu_K = 0.1 per Mpc was not run: its term is 1e-17 (wide binary) to 1e-12 (Pal 4)
    of the hold operator on the body scale (`mbf6_analytic.out`).
14. **f is angle-averaged.** f = Q(<r) / Q_ref(<r), the Gauss-law average of the radial pull over Newton; the
    direction dependence of g is not graded.
15. **MS with the stream** is the free-fall run (H-C2b) plus analytic bounds on the stream (focusing and its share of
    the charge), not a separate mesh run.
16. **Jitter control:** the first two Pal 4 jitter runs fixed their background after jittering and so started held;
    they were deleted, the script fixed (background first, then jitter) and the runs repeated.
17. **Plummer-scale error, found and repaired.** The first Pal 4 set used a Plummer scale of 1.305 r_h instead of
    r_h/1.305 (a 1.7 times too diffuse cluster; found because `mbf6_analytic.out` put the largest g_N at 14.7 pc). All
    Pal 4 runs were set aside and repeated with a = 12.19 pc (m(<r_h) = 0.5 checked). None of the set-aside numbers is
    used or kept in this folder. The wide-binary runs do not use the Plummer scale.
18. **File names.** CANDIDATES.md named a separate `mbf6_static.py`; the static held-EFE solve lives in
    `mbf6_core.py` (`static_efe`) and is called by every run. `mbf6_tables.py` collects the run records.
19. **Jacobian.** Mid-lane, the loop that builds the theta-face cross terms of the Newton Jacobian was replaced by an
    array version (speed only). Checked against the loop version on a random state, both laws: residuals identical,
    Jacobians equal to 2e-13 of entries of size 1e3.
20. **Runs stopped for time.** One wide-binary SS-HJ free fall at 10 T was stopped early to free a slot and rerun at 6 T;
    two MUTATE runs were stopped (one with the old Plummer scale, one too slow because the mutated charge falls into
    the centre and x reaches 1e3) and rerun shorter (0.05 T wide binary, 1 T Pal 4). Stopped runs left no records.
21. **Partial records.** Each run writes a `_partial.json` every fifth diagnostic and removes it at the end; none is
    used or committed.
22. **ISO starts** were run for Pal 4 (canonical) only; the wide-binary ISO runs were dropped for time.
23. **Mass loading in the SS-sticky bracket.** The stream's stuck charge (7 to 80 % of the wide binary's charge per Myr
    at 2 to 20 kAU; 0.02 % per Myr for Pal 4) is not added in the runs; its effect was not computed. Charge stuck from
    the stream carries the host's clock, not the body's.
24. **r_s when f is not monotone.** r_s is reported as the first ladder radius (40 log steps from 0.1 to 30 r_M) where
    f_EFE < 0.5. For the wide binary f stays below 0.5 from there out to 30 r_M, as the definition asks. For Pal 4 f
    falls below 0.5 only in a band and rises again outside (charge on its way through), so RESULT gives the band and
    says that no radius beyond which f < 0.5 exists inside 30 r_M.
