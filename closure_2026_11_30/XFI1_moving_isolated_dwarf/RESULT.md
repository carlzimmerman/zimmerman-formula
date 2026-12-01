# XFI1: an isolated galaxy moving through the cosmic khronon: NOT EVALUABLE / NOT EVALUABLE as frozen; POST HOC (A4) ISOLATED DWARF SWEPT NEWTONIAN / SWEPT NEWTONIAN; and THE ACTION'S WIND IS NOT v_pec

Criteria: FROZEN_CRITERIA.md (8c636fdb33, sha256 in FROZEN_SHA256.txt, frozen 2026-11-30T01:38:47Z, committed alone
before any script). Amendments: A1 (numerical, before the graded launch, c9dd0337ef), A2 and A3 (numerical, stall
handling and run order, 79df5b2db3; A2 written by the lead session on the owner's "Yes, stop them"), A4 (POST HOC, kept
apart). TEST lane, quarantined as XF1 was. Both footings, canonical a0 = 9.3603e-11 / alt a0 = 1.1312e-10 m s^-2, never
pooled. Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED. Not theory
closed. Adopts nothing.

## Words

- **Footing verdicts as frozen: NOT EVALUABLE (canonical) / NOT EVALUABLE (alt).** The cause is one known answer, KA3 (the
  uniform wind with gravity and charge off): coarse max|q - 1| = 1.24e-2 against a frozen line of 1e-2 "on coarse". The
  line was copied from XF1's KB3, which applied it to medium grids and reported coarse (1.27e-2) beside it (A4).
  Every other known answer passes, and the twins bite.
- **POST HOC (A4), KA3 read on the medium grid as XF1 read it (4.96e-3 / 4.95e-3, PASS): ISOLATED DWARF SWEPT NEWTONIAN
  (canonical) / ISOLATED DWARF SWEPT NEWTONIAN (alt).** All six verdict cells (log M_b 8.5, 9.0, 9.5 at 150 and 300 km/s)
  read SWEPT NEWTONIAN on both footings, with 99.92 to 99.98 % of the static phantom swept at 2 to 6 R_d.
- **Stage A, the wind: THE ACTION'S WIND IS NOT v_pec** (xfi1_stageA.out, all PASS). The falling clock is geodesic
  (PAPER70 E2 with P = 0 gives A = 0), so it feels the same large-scale gravity as the galaxy. Their relative velocity
  obeys d[a dv]/dt = 0, so it decays as 1/a. The graded sweep answers the question as PAPER70 and XF1 posed it. The action
  does not pose it that way.

## What the isolated case is, and how it differs from the hosted one

- **The wind.** A hosted satellite moves through a **standing** host clock. That clock is held at rest around the host by
  P (A != 0), so the satellite's orbital speed really is a wind through it. XF1 graded this case, and it stands. For an
  isolated galaxy the surrounding clock is **falling** (rule 3): its normal is geodesic and its velocity field is that of
  a pressureless test flow. The bulk flow that gives the galaxy its CMB-frame peculiar velocity gives the clock the same
  velocity. The cosmic clock is at rest in the CMB frame only on average, not where the galaxy is. What is left is the
  relative velocity from decoupling, redshifted by 1/a. Taking the literature order of 30 km/s at z ~ 1000 (not a lane
  number), that is about 0.03 km/s today. The galaxy's charge and gravity do not have to drag the frame along: it already
  shares the flow.
- **The halo charge (59.5 M_b counted once).** It is the charge of the galaxy's own Lagrangian patch, the frame's charge,
  not the baryons'. It moves with whatever the frame does. In the co-moving reading above it moves with the galaxy. Under
  the literal wind it is the very thing that is swept.
- **When the halo is kept.** A phantom stays as long as the crossing time r/V is longer than the Hubble time. That keep
  speed, V_keep = r/t_H, is 0.27 / 0.38 / 0.54 / 0.81 km/s at 4 R_d for log M_b 8.5 / 9.0 / 9.5 / 10.8 (xfi1_cells.out,
  reported). This is about ten times the redshifted streaming speed and hundreds of times below 50 km/s.
- **Deflection and restoring force** (xfi1_cells.out; S3 and S4 in Stage A). Body deflection gpar = G M_b/(a V^2) is
  0.087 / 0.197 / 0.435 at 150 km/s (dwarfs), 0.022 / 0.049 / 0.109 at 300 km/s, and 5.79 / 1.45 / 0.36 for the control
  at 150 / 300 / 600 km/s. The pull of a displaced phantom on the frame, g_chi - g_q = g_q^2/(a0 - g_q), is g_N in the
  static state. So the restoring force over the inertia is g_N r/V^2: 0.011-0.055 at 150 km/s and 0.003-0.014 at 300 km/s
  for the dwarfs at 4 R_d. It is set by the Newtonian scale, not by the law's g. In the static state the Legendre force
  exactly cancels the charge's gravity on the frame (S3), so the frame streams through the halo at full speed. Where the
  phantom is gone, Bernoulli gives w^2 = V^2 - 2 phi > V^2 (S5): the frame is not stopped.
- **Supply.** The incoming charge q_inf = 5.41 rho_b = 3.36e-8 Msun pc^-3 is 1.5e-5 to 2e-5 of the phantom density at
  4 R_d (supply ratio 5.1e4 to 1.0e5). Even fully focused it cannot rebuild the phantom. The UNIFORM start builds 4e-8 to
  8e-7 of it, and q_inf x 200 changes D by <= 2e-4 dex.
- **PAPER70 / XF1's restatement** ("the galaxy's own charge slows the inflowing frame only marginally at Milky Way mass,
  and not at all for dwarfs") is consistent in sign with the solve for the dwarfs (P4). For the control the solve stalled
  at 50 to 300 km/s (below), so this lane does not test the "marginal at Milky Way mass" half.

## Numbers per cell (xfi1.out; HEDGEHOG start = the law's static phantom, coarse; D = log10(g_dyn/g_static) at 2, 4, 6 R_d)

| footing | log M_b | v (km/s) | D at 2 / 4 / 6 R_d | pure Newton log10(g_N/g) | swept S | words |
|---|---|---|---|---|---|---|
| canonical | 8.5 | 150, 300, 600 | -0.6472 / -0.8673 / -1.0102 | -0.649 / -0.867 / -1.011 | 0.9992 / 0.9997 / 0.9998 | SWEPT NEWTONIAN |
| canonical | 9.0 | 150, 300, 600 | -0.5585 / -0.7722 / -0.9125 | -0.560 / -0.772 / -0.914 | 0.9993 / 0.9997 / 0.9998 | SWEPT NEWTONIAN |
| canonical | 9.5 | 150, 300, 600 | -0.4806 / -0.6871 / -0.8245 | -0.482 / -0.686 / -0.825 | 0.9993 / 0.9997 / 0.9998 | SWEPT NEWTONIAN |
| canonical | 10.8 | 600 | -0.1675 / -0.3099 / -0.4197 | -0.168 / -0.309 / -0.420 | 0.9996 / 0.9999 / 0.9999 | SWEPT NEWTONIAN |
| alt | 8.5 | 150, 300, 600 | -0.6832 / -0.9055 / -1.0492 | -0.685 / -0.905 / -1.051 | 0.9992 / 0.9997 / 0.9998 | SWEPT NEWTONIAN |
| alt | 9.0 | 150, 300, 600 | -0.5932 / -0.8097 / -0.9510 | -0.595 / -0.809 / -0.952 | 0.9992 / 0.9997 / 0.9998 | SWEPT NEWTONIAN |
| alt | 9.5 | 150, 300, 600 | -0.5139 / -0.7237 / -0.8624 | -0.515 / -0.723 / -0.863 | 0.9993 / 0.9997 / 0.9998 | SWEPT NEWTONIAN |
| alt | 10.8 | 600 | -0.1882 / -0.3382 / -0.4516 | -0.189 / -0.337 / -0.452 | 0.9995 / 0.9998 / 0.9999 | SWEPT NEWTONIAN |
| both | 8.5, 9.0, 9.5 | 50 | STALLED (A3) | | | NOT EVALUABLE |
| both | 10.8 | 50, 150, 300 | STALLED (A2, A3) | | | NOT EVALUABLE |

- D is the same at 150, 300 and 600 km/s to the fourth decimal (each row in the table above covers all three speeds).
  The sweep is ballistic, so in a/V units the steady state does not depend on V. Each run sits 1 to 2e-3 dex above pure
  Newton. That is the 0.02-0.08 % retained, which includes A1c's unswept core.
- Up / side / down hemispheres at 4 R_d agree to 1e-3 dex. Steadiness over the last 20 %: <= 3e-6 dex.
- Convergence, coarse -> medium: dD = 5.7e-8 (9.0 at 150, canonical), 6.1e-8 (alt), 8.3e-5 (10.8 at 600, canonical),
  7.5e-6 (alt). Line 0.02.
- Capped faces at r >= 1 a in the graded snapshots: 0 of 10,320 in every graded run. Over each whole run, counting all
  faces, the maximum is 5 to 304 for the dwarfs and 1,281 to 1,549 for the control, all inside 1 a (A1d).

## Known answers

- KA1 PASS (both footings; log M_b 8.5, 9.0, 9.5): the no-wind holds stay on the static law to <= 1.1e-15 dex at
  t = 60, and the static start reads the law to <= 1.9e-16 dex. The control's hold (log M_b 10.8) STALLED and drifted off
  the law (A4.2). A2 had removed it, so it is reported, not required.
- KA2 PASS: XF1's hosted run B1_canonical_r0_V1_transmit_hedgehog_coarse_d10 (Coma UDG DFX1), rerun from XF1's own files
  (sha256 printed in logs/ka_xf1.log; one changed line, the output folder), reproduces its stored snap_04.npz bitwise
  (max |diff| 0 on q, u, v, s). XF1's printed "swept 0.9998", inside its 99.86-100 % sweep, rests on those arrays
  (ka_xf1/ka_xf1.out).
- KA3: FAIL as frozen on coarse (1.24e-2 > 1e-2, both footings). POST HOC (A4) PASS on medium (4.96e-3 / 4.95e-3).

## Wrong twins

- T1, advection off (log M_b 8.5, 9.0, 9.5 at 150 km/s, both footings): D = 0 to 2e-16, which reads KEEPS against the
  true runs' SWEPT NEWTONIAN. **BITES** in all six cases. The control's T1 was not run (A4.3).
- T2, the charge's own gravity dropped (the no-wind hold of log M_b 9.0): D = -0.359 / -0.592 / -0.705 (canonical) and
  -0.397 / -0.634 / -0.751 (alt), failing KA1 by more than 1e-2. **BITES** on both footings.

## Priors (frozen)

- P1: HIT. The action's wind is not v_pec; V_keep is 0.27-0.81 km/s, about ten times the redshifted streaming speed.
- P2: HIT. Every dwarf cell at 150 and 300 km/s is swept, S >= 0.999.
- P3: MISS as stated. The 50 km/s dwarfs and the control at 50 to 150 km/s are STALLED, not PARTIAL.
- P4: HIT for the dwarfs; not tested at Milky Way mass (stalled).

## Said plainly

If an isolated dwarf really moved through the cosmic clock at 150 or 300 km/s, the action would strip its law-level
phantom just as XF1 strips a hosted member's. Within about 60 crossing times of its scale radius the dwarf is Newtonian
at its rotation-curve radii, 0.48 to 1.05 dex below the law. That is far past the 0.10 dex kill line and SPARC's
0.056 dex scatter. On that reading the record's disc rows would be wrong.

The action does not set the problem up that way, though. The clock around an isolated galaxy is falling, not standing.
A falling clock follows geodesics, so it is carried by the same large-scale flow that gives the galaxy its peculiar
velocity, and only a decayed decoupling-era slip of order 0.03 km/s is left. A phantom survives a Hubble time whenever the
wind is below 0.3 to 0.8 km/s. So the isolated case is different from the hosted one, and the difference is in the wind,
not in the mechanics. A hosted member streams through a host clock held at rest. An isolated galaxy and its clock fall
together.

Two warnings go with this:
1. The co-moving reading is an algebraic statement (Stage A, Lean), not a run. Nobody has solved the galaxy and the
   falling clock through formation, where shell crossing, mergers and rule 6's switch could create a slip.
2. Every case this solver could not finish is a slow wind or a deep potential: the dwarfs at 50 km/s, and the control
   at 50 to 300 km/s and even at rest. In those runs the charge runs away (A4.2). So the solver says nothing about
   whether a held halo survives a slow wind in a deep well.

## Limits

- The force kernel is a QUMOND-type closure, g_chi = g_q/(1 - |g_q|/a0). It drops the curl part of the AQUAL constraint.
  It is exact for the spherical start, and the swept states are close to spherical (the hemispheres agree to 1e-3 dex).
- Bodies are Hernquist spheres with a chosen R_d (1.0, 1.4, 2.0, 3.0 kpc) and a = 0.695 R_d; no discs. The wind is along
  the axis, axisymmetric only.
- All incoming charge is treated as charge that can carry the phantom: div P plus dust, with no rule 6 switch. This is the
  generous case for keeping the halo, and the cells are swept anyway.
- Screening is at the L* floor through the stiffness on the fluid only, as in XF1. Its sound speed is far below V
  (M_inf of order 1e5).
- A1c's fixed core keeps <= 3e-4 of the phantom's field at 2 R_d, which biases toward keeping.
- The stalled runs are NOT EVALUABLE. Their checkpoint readouts (xfi1_stalled_posthoc.out) show a solver runaway, not a
  result.
- Wall time, from every run log: 50 finished runs took 9.13 h of process wall, and all runs including the stalled ones
  about 121 h (14 stalled runs, each stopped after 4 to 12 h). The launchers ran 25.6 h elapsed (45,659 s, 1,107 s and
  45,546 s), plus 23 min for the medium KA3 pair, 1.5 min for KA2 and about 5 min of smoke tests (A1). Peak RSS was
  246 MB, at most 4 processes, nice 10, one thread each.

## Files

FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md (A1-A4), xfi1_stageA.py/.out/.json, xfi1_cells.py/.json/.out,
xfi1_hydro.py and xfi1_hydro.diff (against closure_2026_11_08/XF1_moving_host_field/xf1_hydro.py), xfi1_readout.py,
xfi1_ka_xf1.py and ka_xf1/ka_xf1.out, xfi1_runlist.py/.txt, xfi1_run_all.py, xfi1_grade.py, xfi1.out/.json,
xfi1_stalled_posthoc.py/.out, XFI1.lean with compile.txt (exit 0, no sorry, 14 theorems), XFI1_MUTATE.lean with
compile_MUTATE.txt (exit 1, an error inside each of the 14 theorems), run_commands.txt, logs/, parts/<run>/{done.json,
snap_04.npz}.

Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
This lane does not say the data favour the framework or LCDM. Not theory closed. Adopts nothing.
