# R6: an equation of motion for the rule (2026-12-21)
**Verdict: one partial differential equation reproduces the "2 kpc" form of the rule and scores as well on set A, but it is NOT a theory. It works only if the round field was laid down with today's enclosed mass and never had to follow new mass; and it must ride on a medium that moves with each galaxy.**
**Why this is general: in a relaxing potential the flat part never settles more slowly than the round part (PROVED for two classes, section 2). The rule wants the opposite.**
Information only; set A only, not blind; no gate word moves; kappa = 1/2 FITTED; footings never pooled. Set B untouched. Gains are in -2 ln L over the round relation. The coordinator scores drag on a cold fluid, so idea 2 is short here.

## 1. Equation H (slow response)
d psi/dt = D (lap psi - S), S = div[(nu-1) grad phi_N], Phi = phi_N + psi. Start: the round cloud. One constant, l^2 = 4 D t.
Exact solution: psi = psi_static - K*(psi_static - psi_round), K = exp(-r^2/l^2) normalised. Inside l the static flattened field, outside the round cloud. A fixed length, the same in every galaxy of one age.

| l, kpc | clean | clean inside | beyond | all | without best 3: clean, inside, beyond |
|---|---|---|---|---|---|
| 0.5 | +9.8 | -6.1 | +19.4 | -25 | -16, -16, +6 |
| 1 | +35.9 | +8.1 | +21.3 | +45 | +16, -1, +9 |
| **1.4** | **+41.1 (3.0 errors)** | **+12.2 (2.0)** | **+20.5 (2.6)** | **+75** | +23, +5, +10 |
| 2 | +35.6 (3.0) | +12.1 (1.6) | +16.2 (2.5) | +91 | +23, +3, +7 |
| 2.8 | +19.0 | +8.5 | +7.0 | +83 | +7, -1, +1 |
| 4 / 8 | -7 / -50 | +3 / -4 | -9 / -41 | +54 / -10 | |
| the rule (orbit, .02), for comparison | +31.7 | +13.1 | +11.8 | +64 | +17, +6, +3 |

l = 2: canonical / alt +30.0 / +33.5 clean; no mass-to-light gradient +31.3. Start RM-phi instead of RM-s: +27.1. l was picked from seven values on set A, after "2 kpc" was known to do well. No simulated-speed test was made here.
- Settled within 2 kpc in 10 Gyr: D = 0.1 kpc^2/Gyr = 3e21 m^2/s. COMPUTED.
- Action: it is the downhill flow of the static action's energy, so that energy never grows and it is stable; the friction needs a bath. ARGUED.
- Limits: law exact outside a point mass at every time, because start and end are then the same field (by hand). Light: law unchanged outside. Sun and wide binaries: settled within about a parsec, so the action's own answers.
- Checks: r6_heatcheck.py (exact kernel); r6_check2.py (12 against 60 heat steps: at most 0.0023 in ln V).

**What kills it as a theory**
1. *Mass that arrives.* News of new mass needs R^2/(4D) = 2250 Gyr to reach 30 kpc. If the start was laid down when the same baryons were 3 times larger: -6.8 clean, -13.5 beyond; 10 times: -130, -81. With D large enough for 30 kpc (225 times) all is settled: -62.5, the action again.
2. *Motion.* A source moving at v through the medium keeps no field ahead of it beyond 2D/v = 0.65 pc at 300 km/s. The medium must move with each galaxy, and separately with each satellite. A cold dark energy cloud bound to the galaxy could be that rest frame; nothing in the action supplies it.
3. *Vertical pull*, Milky Way-like model at 8.1 kpc, 1.1 kpc up: 86 / 89 Msun/pc^2 (canonical / alt), measured 66.0 +- 4.5.

The wave version (second time derivative) needs a speed of 0.2 km/s: 1500 times slower than a galaxy at 300 km/s. Same death.

## 2. Why "round at once, flat later" is not available to a relaxing potential
- PROVED (Lean): a linear law with no preferred place or direction gives every wave of one wavelength one rate. Round and flat disturbances of one wavelength decay together.
- PROVED (Lean): for any diffusion with conductivities Dr(r) and Dt(r) >= 0, a multipole loses at least as much as the round part with the same profile. The flat part is never slower.
- So the round part must either be remembered (real mass, or H's start) or be fixed by a conservation law. Not covered: strongly nonlinear laws, terms that feed multipoles, conserved real mass.

## 3. The way out that was open: a field with a Gauss law (vectors were a hole of E1)
div g_x = source at all times, so the round part is right at once. Only the part with a curl relaxes: d g_x/dt = J - D curl curl g_x, with J a current that conserves the source. Everything hangs on J.

| J | what comes out | fate |
|---|---|---|
| P: rate of change of (nu-1) g_N | start = round relation; law exact for every round body at once; no memory of mass needed | the curl sits in the disc's layer, so the change-over is set by the disc's THICKNESS, not by radius. COMPUTED: at l = 1 disc length it is the action's field within .005 in ln V to 3 lengths, .009 at 5 |
| F: sources slide on spheres while the disc forms | start = round cloud, reproduced to .001 | l = 1, 2, 4 kpc: clean +26.5, -2.9, -37; inside +8.9, +2.0, -5; beyond +8.2, -10, -33. Without best 3 (l = 1): +16, +2, +3 |
| the baryons' own current (a gauge field) | same, and natural | matter goes round: the frozen field is wound to 2 pi x turns, about 300 times the radial pull after 49 turns. ARGUED; the ratio is in Lean |

F has no local formula for J that ignores rotation; I found none. It also needs a medium that moves with the galaxy.
Description only, action inside and round relation outside: +4.8 clean at 2 kpc, -17.8 at 4 kpc. So P could not win even with a length in radius.

## 4. Other ideas
| idea | result |
|---|---|
| 2 cold fluid with sticking | Drag: Tremaine and Ostriker 1998, astro-ph/9812145 (coordinator's lane). Sticking adds a chance per crossing: 0.7 % for half in 48 orbits; share 1 - exp(-N/N0), not 1/(1+u^2); next to nothing in one cluster passage; no settling without a disc. Its end state is mass in the plane, not the action's field. ARGUED, not scored |
| 3 round part prompt, flat part slow | section 2: closed for relaxing potentials; section 3 for a vector |
| 3b fast conduction along the pull, slow across | the static limit runs from action to round relation with the ratio, at every radius alike; no change-over. ARGUED |
| 3c real mass that slides only along spheres | round part frozen for ever, flat part settles at D l(l+1)/r^2: gives the 2 kpc rule, but the amount of mass is put in by hand. ARGUED |
| 4 static law with a 2 kpc length | potentials: earlier walls stand. Vector, (1 + l^2 curl curl): same layer problem as P. ARGUED from P |
| 5 memory of a round start | equation H; fails on the size of the start (point 1) |
| nonlinear flow of the action's own equation | not solved; its D falls with mu, points 1 and 2 stay. ARGUED |

## 5. Which measurement separates orbit time, 2 kpc and one disc length?
Predicted speeds, middle mass-to-light node, a0 0.9e-10; all switches 1/(1+u^2) (out/differ.out).
- **Set A is weak.** Best: IC2574 at 1.1 kpc, orbit rule 22 km/s, +3.2 over 2 kpc and +4.4 over one length, point error 2.7. UGC00731 at 1.8 kpc: +2.7, +3.6, error 2.4. NGC4068 at 0.6 kpc: 2 kpc below one length by 2.3, error 3.4. These are inner points, where random motion matters.
- **Giant discs of low surface brightness are the test for one length** (Malin 1 type; its own numbers not looked up). Model of 1.5e11 Msun, length 20 kpc, canonical, at 8 kpc: orbit 101, 2 kpc 105, one length 87 km/s; at 4 kpc 66, 69, 51. Real ones have bulges, not modelled.
- **Orbit time against 2 kpc: the vertical pull of the Milky Way.** At 8.1 kpc: 88 / 92 against 75 / 77 Msun/pc^2 (canonical / alt); one length 76 / 77; measured 66.0 +- 4.5. Orbit rule off by 5 to 6 errors, 2 kpc by 2. Baryons fixed (E4's model), so not a full test. In speed the two differ by 0.6 km/s or less there.
- Age: equation H moves the change-over as sqrt(age), 0.6 kpc at 1 Gyr; the orbit rule as V x age.

## 6. Files
r6_make.py, r6_vector.py, r6_score.py KEY, r6_check2.py, r6_heatcheck.py, r6_differ.py, r6_numbers.py; run_all.sh remakes the tables and part of the scores. Scores: ../parts/trials_R6.tsv. Lean: compile.sh; SHO39_R6.lean compiles (no sorry, standard axioms), the twin with altered statements fails.
