# MBF9 departures (phase 1)

Each departure from `CANDIDATES.md` (committed alone before any number) and from part A of
`../FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md`, with the reason. Frozen lines were not changed. Information only;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## D1. The wide binary's co-falling start has no hold solution (A2 as written cannot be built)

S-COF as A2 and CANDIDATES section 3 define it (the isolated held charge inside D, MBF4's linear-dielectric layer on
D's surface, the static EFE charge outside D) has no solution of the hold equation at t = 0 for the wide binary, on
both footings and at both R choices (r_t,law and r_t). The Newton solve stalls at a relative residual of 5e-5 to 3e-4,
with the residual in the two radial rows on D's surface. What was done to test the failure (verified as hard as a win):

- up to 200 Newton steps (unchanged);
- the layer scaled by 0.75, 0.5, 0.25 and 0 (canonical, R = r_t,law): every one fails;
- other radii at x_e = 1.8995: R_eff 0.48, 1.59 and 2.55 fail;
- the coarse "lo" grid and the core at 0.15 r_M (the convergence checks of CANDIDATES section 1, in the run table);
- a direct scan in x_e and R (`mbf9_cof_scan.out`) and a continuation in the external field at fixed R, each solution
  the next guess (`mbf9_cof_cont.out`, numbers in RESULT_PHASE1.md section 2): the construction solves up to x_e about 1.6 at R_eff 1.25 and about 1.1 at R_eff 0.99,
  but |grad Xi| on D's surface grows from 8 to 770 (hold flux 0.885 to 0.9985, against the cap 1 of law S) before the
  solve is lost. The wide binary's fields are 1.57 (alt, R_eff 0.99 at r_t,law) and 1.90 (canonical): beyond the
  points where the solve is lost.
- a variant with the layer the non-linear exterior problem itself needs (`--start cofnl`, Xi fixed to the isolated state
  plus a constant inside D): the exterior hold solve does not converge either (canonical, R = r_t,law).

Reading: the hold flux x/(1+x) of law S is capped at 1 (Lean `flux_cap`). A charge-free sphere that co-falls inside
an external field must collect the host's held flux on its surface; MBF4's linear layer needs a pole flux of
3 x_e/(1+x_e), which reaches the cap at x_e = 1/2 (Lean `linear_pole_flux_cap`); the non-linear solution survives
somewhat further, with a surface gradient that diverges, and is lost below the wide binary's fields. This is a
numerical finding on the lane's grids, not a theorem: no proof is offered that no solution exists.

Consequence for the words: S-COF has no per-system word for the wide binary ("S-COF NOT CONSTRUCTED"); p1 and p2 there
are NOT EVALUABLE; the lane word, which needs every start of every named system, is NOT EVALUABLE on the frozen line,
with the remaining starts stated. No frozen line was moved to give the wide binary a word.

## D2. The stiffness relaxation: friction time 30 t_M, not 2 t_M; three passes of the test, not one

CANDIDATES section 1 item 2 set the damped relaxation of the L* states to a friction time 2 t_M, stopped when every
share changes by less than 1e-3 per 10 t_M. With 2 t_M the relaxation is strongly over-damped and creeps (Pal 4
canonical, EFE state: the largest change per 10 t_M was still 2.4e-3 at 600 t_M). The fixed point of a damped
relaxation does not depend on the friction time, so 30 t_M (near critical damping) was used, with the test required on
three successive 10 t_M checks and a cap of 2000 t_M. All four EFE states and all four isolated states of Pal 4 and
Pal 3 met the test (450 to 900 t_M). The over-damped first try (its record was overwritten by the re-run; numbers from
the run log) still differed from the converged state by up to 0.17 in share at 13 to 27 r_M after 600 t_M, i.e. it had
not converged.

The diffuse clouds of S-FORM2 bracket (ii) under L* (a = 10 a_f) did not meet the test within 2000 t_M on three of
four (Pal 4 alt, Pal 3 canonical and alt); their bracket (ii) starts use the state reached at 2000 t_M, stated as such.

## D3. Starts with no own charge (S-FORM1, S-FORM2 bracket i): solver normalisation

With no own charge the hold equation has no source and the solver's relative residual has no scale (the first try
stopped with "Factor is exactly singular"). For these starts only, the hold solver's normalisation is given the source
of one body mass (4 pi G M_b), so its absolute tolerance is the one it has in the runs with a held charge, and the
t = 0 host field is solved from the uniform field with up to 200 Newton steps (as the static states). The physics is
unchanged. S-FORM2 bracket (ii) for the bare law starts its t = 0 solve from the diffuse cloud's own static state
instead of the final body's.

## D4. Implementation notes (before any graded number)

- The first driver did not stop when the run length was not a multiple of the output step (it stepped with dt = 1e-12
  forever); fixed before any graded run finished. No number was read from the stuck runs.
- A scheduler restart re-launched one run that had just finished (WB alt S-REL); the duplicate was stopped, the first
  run's record kept.
- Back-reaction bookkeeping (found by a run, fixed, runs repeated): MBF5's pull on the baryons gives the grid baryons
  the host's uniform field (through -d_z phi) but the core baryons only the box charge's pull. For a body of fixed shape
  that is a constant and cancels against the reference (S-REL, S-COF, S-SLOW, S-FORM1: unchanged). In S-FORM2 of the
  wide binary the cloud contracts into the core (85 per cent of the baryons end inside r_in), so the computed fall
  rate drifted down to 0.165 g_ext and the body was in effect partly held. The core baryons now also feel the host's
  field; the wide binary's four S-FORM2 runs (canonical) were repeated with the fix: the fall rate now ends at 0.995
  g_ext and the shares at 10 kAU hardly move (bracket ii 0.1098 before, 0.1101 after; bracket i 0.011 and 0.0114).
  The alt runs of S-FORM2 were all launched after the fix. The superseded records are kept untracked in `superseded/` and are not graded.
- The stiffness force was not in the residual at release of the first L* S-COF runs; it was added to the driver and
  computed for those four starts by t = 0 runs (`runs/*_stiffres_t0.json`). The dynamics always included it.

## D5. The stability class when the unperturbed state collapses anyway

A3's stability lines are "decays to within 0.02 of the unperturbed run" (STABLE) and "grows beyond 0.1" (UNSTABLE).
For p1 on Pal 4 bare both are met: the change in f_rel grows from 0.06 at t = 0 to 0.13 at r_h at 2.8 t_f, and is
0.000 at the end because both runs end with no charge. The frozen text does not say which line rules; the aggregator
reports UNSTABLE (the growth line, met first) and RESULT states both. The aggregator's first version counted the kick
itself at t = 0 (0.35 at R, by construction of p1) as growth and printed UNSTABLE on that basis. It was corrected after
that output was seen: growth is now a change above 0.1 that exceeds the kick at the same radius, after t = 0. The
corrected rule gives the same word, on the 0.13 at r_h. The same holds for p1 on Pal 4 L* (growth 0.49 at R/2 at 0.1
t_f; difference 0.0000 at the end, the same r_e*).

## D6. What was not run, or not run as planned

Listed in RESULT_PHASE1.md section 6 with reasons (wall time on a shared machine).
