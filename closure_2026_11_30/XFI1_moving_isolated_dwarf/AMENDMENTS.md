# XFI1 amendments

## A1 (2026-11-30, before any graded run; numerical, prompted by smoke tests)

Committed with the scripts and before the graded launch. What prompted it, disclosed in full: five smoke runs of the solver
to t = 2 (a/V units; the graded runs go to t = 60) on the canonical cells log M_b 9.0 at 150 km/s, 8.5 at 50 and 300,
10.8 at 50 and 600, deleted afterwards. Their diagnostics showed (i) with XF1's force update every 10 steps the nonlinear
Legendre force overshot (up to 700 times the body's gravity between updates) and drove |a_q| past a0 on 7 % of the
faces; (ii) the midpoint Legendre table of xf1_field gave the spherical static start spurious l > 0 moments (0.6 % on the
second face); (iii) the excised core r < r_in held no charge, so the static balance failed on the first face; (iv) after
the fixes the capped faces sit at r <= 0.39 a (Milky-Way-mass cell, 9 % of all faces) and at the inner face r_in only for
the dwarfs, well inside the first readout at 2.88 a. Seen as well: the smoke runs' transient readouts at t = 2 (D at 2 R_d
of -0.03 to -0.08 dex, at 6 R_d -0.005 to -0.008 dex, the sweep under way and not yet steady) and the no-wind hold of
log M_b 9.0 reading D = 0.0000 at t = 2. No graded number existed.

Changes (numerical only; the equations, inputs, readouts, lines and words of FROZEN_CRITERIA.md are unchanged except A1d):
- A1a. The charge forces are updated every step (XF1: every 10), and the time step is also limited by the force,
  dt <= 0.25 sqrt(dx / |F|).
- A1b. The multipole moments use cell-averaged Legendre weights, [P_{l+1} - P_{l-1}] / ((2l+1)(cm - cp)), so a theta-uniform
  charge has exactly zero l > 0 moments.
- A1c. The static phantom inside r_in (4 pi g_q(r_in) r_in^2 / kq) is a fixed central charge of the HEDGEHOG runs. It is
  not swept, so it biases the readouts toward keeping, by at most 3e-4 of the phantom's field at 2 R_d (stated).
- A1d. |a_q|/a0 is capped at 0.99 (frozen: 0.999), and the NOT EVALUABLE test "more than 1 % of faces capped in any graded
  run" counts the faces at r >= 1 a only (the first readout is at 2.88 a); capped faces inside 1 a are reported per run.
  Reason: where g >> a0 the static charge field sits at |a_q| -> a0 (the polarization saturates), so any displacement of
  the core charge meets the closure's singular barrier; the barrier pins the core charge and is resolved by the cap.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## A2 (2026-11-30, numerical; before any graded number; on the owner's word "Yes, stop them")

What prompted it: the four runs of the Milky-Way-mass control at 50 and 150 km/s (cells 12 and 13, HEDGEHOG, coarse, both
footings) stalled. Their force-limited time step (A1a) kept shrinking, roughly halving every 1.5 h of wall time: cell 12
reached t = 3.82 (canonical) / 4.28 (alt) of 60 with dt 5.4e-8 / 7.3e-8, cell 13 reached t = 32.2 / 29.0 with dt 1.9e-7 /
1.5e-7, after about 12 h each (the finished runs took 0.6-2 h). At that rate none reaches t = 60. The runner was stopped
with SIGTERM (each run checkpointed, exit 3); state.npz is kept in parts/.

Change: the ten runs at cells 12 and 13 (lines 5-8 HEDGEHOG on both footings, and the uniform / nowind / noadvect runs at
cell 13 on both footings) are removed from xfi1_runlist.txt and are NOT EVALUABLE (STALLED: the time step collapses). The
control at 300 and 600 km/s (cells 14, 15) stays in the list. The control's per-cell words (criteria line 105) are reported
beside the verdict and do not enter it; the dwarf cells and their known answers are unchanged. P3 in the criteria named the
control at 50-150 km/s as the most likely PARTIAL; it is reported as NOT EVALUABLE instead. No graded number existed.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## A3 (2026-11-30, numerical scheduling; written before any readout of the runs it touches)

What prompted it: after A2's relaunch, the four dwarf runs at 50 km/s that the heaviest-first order put next (log M_b 9.0
and 9.5, cells 4 and 8, both footings) showed the same collapse of the force-limited step as the control at 50-150 km/s:
dt fell from about 8e-5 to 1e-6 by t = 4.1-5.7 of 60 within 18 minutes of wall time. They were stopped with SIGTERM
(checkpointed, exit 3). No readout of these runs had been taken when this was written.

Change: (a) the run list is reordered so that the six cells of the footing verdict (log M_b 8.5, 9.0, 9.5 at 150 and 300
km/s), the known answers and the twins run first, then 600 km/s, the control at 300 and 600, the reported UNIFORM runs
and the q_inf x 200 bracket (log M_b 9.0 at 150 km/s, both footings: in the criteria's inputs but missing from the first
run list; added here), and the 50 km/s dwarf cells last; (b) any run still unfinished after 4 h of wall time is stopped
(checkpointed) and reported STALLED, NOT EVALUABLE for its cell, as A2 did for the control at 50-150 km/s. A stalled cell
of the six verdict cells makes the footing verdict PARTIAL at most (the criteria's "anything else"). The verdict lines,
words and known answers are unchanged.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## A4 (2026-11-30, POST HOC: written after the graded numbers)

1. KA3 line. The criteria say "the uniform wind holds to 1e-2 on coarse (XF1 KB3's line)". XF1's KB3 applied the 1e-2
   line to its medium grids and reported coarse (1.27e-2 / 1.20e-2) beside it; this lane copied the line onto coarse by
   mistake. As frozen KA3 FAILS on both footings (coarse max|q - 1| = 1.24e-2 at r = 0.126 a, theta 179 deg, next to the
   inner boundary on the downstream axis; 1.05e-2 at r >= 1 a), so the footing verdicts read NOT EVALUABLE as frozen.
   POST HOC, the gravity-off run was repeated on the medium grid, as XF1 ran KB3: max|q - 1| = 4.96e-3 / 4.95e-3 (XF1
   medium 5.1e-3), PASS. The POST HOC reading with KA3 on medium is printed in xfi1.out beside the frozen verdict and is
   kept apart from it.
2. Stalled runs read at their checkpoints (xfi1_stalled_posthoc.py -> xfi1_stalled_posthoc.out), reported only, never
   graded: every stalled run (the dwarfs at 50 km/s, the control at 50, 150 and 300 km/s, and the control's no-wind hold
   at 150 km/s) shows the charge piling up inside the readouts (retained fraction 8 to 4764 times the static phantom), at
   the same time as the force-limited step collapses. The control's no-wind hold, which starts on the static law, drifts
   away from it (retained 8-20 by t = 20), while the dwarf holds stay on it to 1e-15 dex. This is a runaway of the solver
   (the frame plus the charge's own gravity, with the closure capped at 0.99 where the static field sits near a0); it is
   not read as the galaxy keeping its halo and not as anything else.
3. The control's T1 twin (advection off, log M_b 10.8) is not run: A2 removed it with the rest of cell 13, and A3's list
   did not restore it. The control's no-wind hold was restored by A3's list (not said in A3) and STALLED.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
