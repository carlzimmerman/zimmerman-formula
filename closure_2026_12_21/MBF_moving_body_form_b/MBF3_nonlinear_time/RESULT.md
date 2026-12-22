# MBF3 result: form B's weak-field clock system, solved non-linearly and in time for a body moving through a clock at rest

Information only: this lane moves no gate word and adopts nothing. kappa = 1/2, 5.41 and L* are FITTED. The footings
(canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) were run separately and are never pooled. The clock's cold component
is cold dark energy, not a particle. The lead decides the lane's word; below is this lane's reading. Departures:
`DEPARTURES.md` (19 items; the main ones are the rigid held core, the three continuations after streams meet, and the
job list cut for machine load). Candidates first: `CANDIDATES.md` (commit 99fc25dc74).

## Reading in plain words

**The answer depends on two things the frozen equations do not fix: whether the body already holds its clock charge
when it starts moving, and what the single clock field does once two streams meet. It does not depend on the footing.**

1. **Unheld start (a body entering a clock at rest with no held charge): the law is never assembled, at any speed,
   w = 0 included.** f stays at the grid's floor (|f| <= 0.004 at every graded radius, 10 Gyr) for 1e10 and 1e11 Msun on
   both footings. The charge the body can gather from today's ambient clock (5.41 Omega_b rho_crit) is 0.2-11 per cent
   of the held phantom inside 10-100 kpc even if all of it fell in (K1 bound), and in the deep regime the charge's own
   pull cancels (only the baryons' Newton pull gathers it). This is not a speed threshold; it is X15's bare-G statement
   and O1/H5's "no capture", now from the non-linear time-dependent system. Word for this start, both footings,
   mu_K = 0: the frozen lines do not fit it; the nearest is LAW-LOST-ABOVE-v with v_t = 0 (lost at every speed).
   The w = 0 unheld run (1e11, canonical; stopped by the 1500 s wall cap at 3.4 Gyr) gathers charge as t^2
   (4.6e8 Msun inside the core by 3 Gyr; f(10 kpc) 0.004 -> 0.014, f(30) 0.003, f(1) 0.78); continuing at that rate it
   would reach the K1 bound (5e9 Msun, f(10) <= 0.11) by about 10 Gyr. So at rest the law begins to assemble from the
   centre outward, far too slowly to matter at the graded radii within a Hubble time; at 230 km/s the gathered charge
   stays at 3e6 Msun.

2. **Held start, multi-stream continuation (the held charge and the ambient stream pass through each other):
   LAW-SURVIVES-MOTION, exactly.** In a held state Xi - phi is constant, so no clock element feels a force; the ambient
   stream stays uniform and adds nothing to the sources. Numerically f = 1.000 +- 0.004 (min over directions) at every
   graded point, 46-1000 km/s, both masses, both footings, steady over 10 Gyr. But this continuation makes the clock
   field sigma two-valued everywhere the streams overlap: the single foliation the theory is built on is broken there.

3. **Held start, single-stream clock continuation (one sigma, its Hamilton-Jacobi viscosity solution; this is the
   literal single clock carried past the first crossing): LAW-LOST-ABOVE-v in the steady state, with v_t at the
   escape-speed scale; NO STEADY STATE within 10 Gyr when the held halo's edge starts at Mpc.**
   - Where the ambient stream meets the held halo, a front forms and runs inward at about w/2 whatever the charge
     density (a Burgers shock: the clock's velocity does not care how much charge it carries). Behind it the halo's
     charge is swept downstream and the law's extra pull goes.
   - The front stops where the body can hold the stream: r_cap ~ 2GM/w^2 (H5/O1's capture radius, reproduced here
     from the time-dependent run, not assumed). From a held sphere of 300 kpc, 1e11 Msun at 230 km/s (canonical): the
     front stops at 11 kpc on the upstream axis by 2 Gyr and the state is steady from about 4 Gyr; f(10 kpc) = 0.96,
     f(30) = 0.37, f(100) = 0.12-0.13 (direction-averaged) at 10 Gyr. r_cap = 16 kpc; the outside value follows
     roughly r_cap/r. Steady-state thresholds therefore sit near v_t(f = 0.5) ~ sqrt(4GM/r) (about 1.4 x Newton escape
     speed at r): for 1e11 Msun, about 240 km/s at 30 kpc and 130 km/s at 100 kpc; for 1e10 Msun, about 75 and 40 km/s.
     These are estimates from the r_cap/r scaling checked on one steady run (1e11, 230 km/s), not a scan.
   - How long it takes depends on where the halo meets the ambient (DEPARTURES 6). With the halo's edge where the held
     charge falls to the ambient density (r_eq = 2.6 / 4.6 Mpc for 1e10 / 1e11), the front has not reached 100 kpc by
     10 Gyr below about 230 km/s (1e10) or 450 km/s (1e11): f_min_dir(100 kpc, 10 Gyr) = 0.78 at 230 (1e10), 0.89 at 450
     (1e11), and f collapses once the front arrives (1e10 at 600 km/s: front at the core at 5.5 Gyr, then f = 0.05-0.1;
     1e11 at 1000 km/s: f between -0.2 and 0.09). With a 300 kpc held sphere it takes 1-2 Gyr at 230 km/s.
   - Footings agree: canonical and alt differ by <= 0.02 in f at every common point before the front arrives (e.g.
     1e10 at 230: 0.778 / 0.784 at 100 kpc; 1e11 at 450: 0.887 / 0.908).

4. **Held start, single-stream sticky-charge continuation (density and momentum conserved; a bracket, not a gradient
   flow):** f >= 0.92 at every graded point for 46-370 km/s, 1e11, both footings at 230 (min over directions 0.919 at
   370 km/s, 100 kpc); for 1e10 the front reaches 100 kpc by 10 Gyr at 230 km/s (f_min_dir 0.72-0.73, both footings)
   and at 370 km/s it piles charge into a shell inside 100 kpc (f up to 1.56) and the hold solve fails at 8.5 Gyr.

**mu_K.** mu_K = 0: everything above. mu_K = 0.1 per Mpc: NOT EVALUABLE in this lane: the static line-47 solve does not
converge on the 20 Mpc grid with psi = 0 on the outer sphere (8 of 8 cases), so there is no held state to start from;
the expectation that it changes nothing inside 100 kpc (CANDIDATES E5) is untested. mu_K = 1e9 per Mpc: NOT EVALUABLE
for the moving question: the static field is not the law beyond the onset scale (r_M/mu_K^2)^(1/3) (0.7 kAU for the Sun,
0.2 pc for 1e11 Msun; g/law = -27 to 30 between 1 and 10 kAU, box-dependent), so there is no static law to compare with.

**1 Msun (DEPARTURES 13; stated, not run to 10 orbital times).** Stiffness as adopted: at 1-100 kAU the static extra pull
is the hedgehog GM/L*^2, (r/L*)^2 <= 5e-4 of Newton, below the frozen 10 per cent line, so nothing is graded.
Stiffness off: multi-stream, f = 1 by the same identity (with a uniform external field and a prescribed velocity);
single-stream, r_cap = 2GM/w^2 = 0.034 AU at 230 km/s, so the law is lost at all of 1-100 kAU once the front arrives
(about 4 kyr to cross 100 kAU at w/2); unheld, the ambient Galactic charge inside 100 kAU is about 3e-3 Msun against a
held phantom of about 0.3-0.5 Msun (f <= 0.006).

**Against MBF2 (blind; one single-valued clock, Godunov Hamilton-Jacobi).** My continuation (b) is the same continuation
in a different scheme, and it agrees on the mechanism: the law is stripped once the at-rest clock front arrives, the
front moving at about w/2. From a 300 kpc held sphere at 10 Gyr: 1e11 at 46 km/s keeps f >= 0.99 (avg) at 10-100 kpc and
is lost beyond about 16 kpc at 230 km/s, which brackets MBF2's v_t ~ 65 km/s but does not pin it. 1e10 at 46 km/s keeps
f = 1.00-1.05 at 3-30 kpc and 0.83 at 100 kpc (avg; front stalled near 20 kpc on the upstream axis), so at 30 kpc my v_t
for 1e10 is above 46 km/s where MBF2 quotes about 33 km/s. Likely sources: the start (my velocity rises smoothly as
r^2/(r^2 + 300^2), not as a step at 300 kpc), the radius and direction at which v_t is read, and my rigid core
(DEPARTURES 2). This needs the lead's comparison at matched radius and start; it is not resolved here.

## Controls

| control | result |
|---|---|
| C1 static law on the grid, mu_K = 0 (both footings, both masses, lo and hi resolution) | max error 1.95e-3 (at 1 kpc); <= 1.1e-3 at 3-100 kpc. PASS |
| C1z discrete held state: force on the charge, max |grad(Xi - phi)|/g | 5e-15. PASS |
| C1 dynamic: w = 0 held start run for 10 Gyr (1e10, 1e11, both footings) | f = 1.0000 at every graded point, steady |
| C4a Galilean boost of Xi and the clock velocity (sympy) | Xi' - Xi = 0, v' - v = w. PASS (the MUTATE twin, boost term removed, FAILS) |
| C4b boosted held state, no ambient, 10 Gyr (1e11, w = 1000) | f = 1.0000 everywhere, steady |
| Mutation (drop +grad Xi on the charge), held2 1e11 at 230 | the held charge falls; the hold equation loses its solution at 0.004 Gyr (f already 1.005 at 10 kpc). BITES |
| Mutation, unheld 1e11 at 230 (3 Gyr) | identical to the unmutated run (f at the grid floor either way): does NOT bite; the unheld result does not test the grad Xi term |
| Stiffness on (1e11, 230, held single-stream) | identical to stiffness off to 4 decimals |
| Convergence (1e11, 230, held single-stream, 10 Gyr): lo vs hi resolution vs box doubled | f_up(100 kpc) 0.9668 / 0.9636 / 0.9654; avg 1.0000 / 0.9998 / 1.0001; front 1195 / 1071 / 1057 kpc (one log cell) |
| controls script | `mbf3_controls.py`: 4/4 PASS; MUTATE 1/4 (C1z and both C4a fail as required) |

## Time-dependent behaviour and crossings

- Held multi-stream: steady from t = 0. The crossing flag fires at 0.5-8 Gyr behind the core (downstream axis, 4-64 kpc)
  where the absorbing core casts a shadow in the ambient stream; it does not move f (<= 0.004).
- Held single-stream: the front is a converging velocity jump on the upstream axis (flagged at 3.5-10 Gyr where it is
  inside about 500 kpc); it is the run's main event, and where it reaches the rigid core the hold solve can fail
  (1e10 at 370 km/s, 8.6 Gyr; 1e10 at 230 km/s from 300 kpc, 1.5 Gyr). f values after the front passes are upper bounds
  (the core keeps its held charge; DEPARTURES 2).
- Unheld: at 230 km/s steady at the floor; the absorbed charge after 10 Gyr is 3e6 Msun (1e11) and 5e5 Msun (1e10). At w = 0 it grows as t^2 (item 1); not steady at 3.4 Gyr.

## Rows (section 5 of the frozen criteria), for the lead

Every pass of G1, G3-G9, G12, G13a and G14 that uses a static held solution for a system moving relative to its clock
assumes the multi-stream reading or a held charge co-moving with the system. In the single-clock (HJ) reading such a
solution holds only inside r_cap = 2GM/w^2 once the front has arrived; for satellites and globulars moving at 100-300
km/s through a host clock that is far inside their own radii, so those rows would lose the law (H5/O1's velocity
screening). Not computed here: by how much each row's deciding number moves.

## Files

`mbf3_core.py` (solver), `mbf3_run.py` (one run), `mbf3_batch.py` (job list as finally run), `mbf3_sched.py` (scheduler,
at most 6 workers), `run_controls_batch.sh`, `mbf3_controls.py` (+ `.out` / `.json` / `_MUTATE.*`), `mbf3_aggregate.py`
-> `F_TABLE.tsv`, `THRESHOLDS.tsv`, `mbf3_aggregate.out`, `mbf3_figs.py` -> `mbf3_f_vs_w.png`, `mbf3_front.png`.
Run outputs: `runs/*.json` (committed, small); `runs_solar/` (information only). Logs are not committed.
F_TABLE's `start` column is boosted_held / unheld; the `reading` column names the continuation; `variant` marks the
300 kpc start (req300) and the stiffness run; `breakdown_Gyr` marks a hold-solve failure. THRESHOLDS covers the
r_eq = 2.6 / 4.6 Mpc start at 10 Gyr (not the steady state) and is read with item 3 above.
