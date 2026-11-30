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
