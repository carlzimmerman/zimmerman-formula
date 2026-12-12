# RCM1 — VERDICT: the retained cold mass of the forest-range members, computed by infall

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md` (commit cafcfcd453, committed alone before any run). Numbers: `NUM_RESULT.md`,
`rcm1.out`, `rcm1.json`; mutations `rcm1_MUT.out`, `rcm1_MUT.json`; run log `run_rcm1.txt`.

## Word

**RETAINED MASS EXCLUDES THE MEMBERS** (no suffix).

No member (constant comoving k_c = 15, 30, 100 per Mpc) passes KiDS and G5 on both footings in any of the three
force readings (N, L, LB). All 18 primary KiDS points fail. No bracket changes a class; resolution moves stay under
10 %; every run completed; all known answers pass; all three mutations bite.

## What was computed

KHL1 found that the raw KiDS grader reads the cold mass a host keeps, not the stiffness: keeping 0.25 or more of
R M_b fails, keeping 0.05 passes KiDS and G5. The fraction had been an input (0.76, a median of a linear transfer
estimate). Here it is computed: one-dimensional infall of the cold fluid (QX10's n = 1 barotrope with the member's
pressure) onto a host on a ramp, from z = 10, with the host's own sphere put in as a top-hat that collapses at
z = 2, under three readings of the force.

## Result in plain words

- **Newton reading (N).** The host keeps 1.25 to 1.37 of R M_b at z 0.3 (1.42 to 1.57 at z 0), at every host mass
  and nearly the same at all three members. KiDS: z_all +4.79 to +4.90, fail on both footings. G5: member 15 passes
  (0.17 M_b), members 30 and 100 fail.
- **Law on the host only (LB).** 5.8 to 17.8 of R M_b. Fail.
- **Law on host and cold mass (L).** 550 to 43,000 of R M_b: the reading collapses the background itself
  (zero-velocity radii of tens of Mpc). Fail; read it as a reading that does not make a halo.
- **Why the member does not matter.** The members' Jeans masses are far below a galaxy's cold supply
  (lead's arithmetic: 1.3e9, 1.6e8 and 4e6 solar masses at k_c = 15, 30, 100, against 5.6e10 to 5.6e12 in the
  spheres), so the pressure cannot hold the cold part out of a collapse that is put in, and the whole sphere ends
  inside the static core's radius (the collapsed sphere's virial radius is about 94 kpc for the median host; the
  read radius is 106 to 161 kpc). The number the graders see is set by how much cold mass takes part in the
  collapse, not by the stiffness member.

## Rows that set no word, and what they show

Without the top-hat (the host's pull alone, cold fluid starting at the mean density), the Newton reading gathers
0.09 to 0.14 of R M_b. At that level KiDS passes on the canonical footing for all three members (z_all +1.35 to
+1.41) and fails on the alternative footing (z_all +2.01 to +2.08); G5 passes for members 15 and 30. In the other
two readings the unperturbed rows are still far above R M_b.

So within the Newton reading the open question is the initial condition of the cold fluid: whether it shares the
host's collapse (it then fails KiDS by a wide margin) or is only gathered by the host afterwards (it then sits at
the edge: passing on one footing, failing on the other). The criteria fixed the top-hat as the primary setting and
these rows as information; no word is drawn from them.

## Checks by the lead

- `python3 rcm1.py --final` re-run from the part files: `rcm1.out`, `rcm1_MUT.out` and `rcm1_MUT.json` identical
  byte for byte; `rcm1.json` identical except the timing field.
- Known answers read in `rcm1.out`: the unmodified QX10 engine reproduced with relative difference 0; the dust
  top-hat's turnaround and density; FLH1's dust field within 0.2 %; KHL1's KiDS point reproduced to the last digit
  (k = 0.5054993984466515); QX10's G5 masses.
- Independent arithmetic for the size of F_c in the Newton reading (above): a collapsed sphere of virial radius
  below the read radius gives F_c of at least 1 before secondary infall, as the runs show.
- Mutations: K raised 1e4 times removes the retained mass (falls by 0.9994, line 0.5); halving the supply and
  doubling host and sphere move the retained mass by 0.60 and 0.98 (lines 0.2). One-sided lines, wide margins.
- Departures: the eleven listed in `NUM_RESULT.md` (literal or stricter readings; numerics chosen before any lane
  run; one retry of a run that reached its step cap, which then completed). None changes a class.

## Limits (as frozen)

- Spherical, one host alone on a ramp; no neighbours, mergers, tides or external field; no baryon physics.
- The n = 1 barotrope is QX10's nonlinear reading of the stiffness. The record has no three-dimensional nonlinear
  equation of motion for the split law; the three force readings bracket the record's disagreement and none is
  derived here.
- The collapse of the host's own sphere is put in at z = 2 in the primary runs; they test whether the member's
  pressure lets the cold part follow, not whether the sphere collapses.
- KiDS through KHL1's picture (B) only; G5 through QX10's static solver only. The graders receive the static end
  state at the computed mass, not the run's own profile.
- This is a test of retention for three members under three force readings. It is not a test of the law, and a
  pass here would not have been a pass of the theory.
- Compute: about 14.7 process-hours, above the 10-hour estimate (the L runs); the frozen order was kept and nothing
  was dropped.
