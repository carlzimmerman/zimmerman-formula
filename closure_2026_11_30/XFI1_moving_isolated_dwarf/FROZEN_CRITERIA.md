# XFI1 frozen criteria: an ISOLATED galaxy moving through the cosmic khronon (is its law-level phantom swept?)

Frozen before any script of this lane exists. TEST lane, quarantined as XF1 was: it grades a limit the record states and
never graded; it changes no adopted rule and adopts nothing. Cold dark energy is a gravitating field component, never a
particle. kappa = 1/2 and 5.41 FITTED. Not theory closed. Both footings, canonical a0 = 9.3603e-11 / alt a0 = 1.1312e-10
m s^-2, graded separately and never pooled. Lane id XFI1 (no hit in the repository or in `git log --all`).

## What was seen before freezing

- The lead session's brief for this lane and, before freezing, its second message carrying an outside model's spec for the
  same test (items folded in below and marked [OS]: v_pec 600 km/s, resolved baryon profiles, the known answers, an
  advection-off wrong twin, a kill line of 0.10 dex). Those items are claims to verify, not inputs.
- neon_push/START_HERE.md, neon_push/01_THEORY.md.
- closure_2026_11_08/XF1_BRIEF_2026_11_08.md; closure_2026_11_08/XF1_moving_host_field/FROZEN_CRITERIA.md, RESULT.md,
  xf1_stageA.out, xf1.out (head), xf1_hydro.py, xf1_field.py (head), xf1_cells.py (head), parts/*/done.json wall times.
- qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex, the lines that name XF1 (rows 178, 285,
  304, 311, 324): the limit "the sweep XF1 finds for hosted members would also act on an isolated galaxy moving through
  the cosmic khronon at its peculiar speed ... the galaxy's own charge slows the inflowing frame only marginally at
  Milky Way mass, and not at all for dwarfs", stated, not graded.
- `git log --oneline -60` and `ls closure_2026_11_2*/ closure_2026_11_30/`: no lane on an isolated moving galaxy.
- No number of this lane existed when this file was written.

## The question

Does an isolated SPARC-like galaxy moving at v through the cosmic clock frame keep its law-level phantom inside its
rotation-curve radii, or is it swept Newtonian as XF1's hosted members are? And is the isolated case different from the
hosted one: what is the wind for an isolated galaxy in the action?

## Stage A: the wind and the algebra (sympy, exact; xfi1_stageA.py -> xfi1_stageA.out)

- S1 (the falling clock is geodesic). From PAPER70 (E2) with P = 0 and Pi_+ = 0 (rule 3's falling state):
  A_m = 0, so the clock's normal is geodesic; in XF1's Newtonian frame equation (XF1 A1, Dw/Dt = -grad phi + grad chi
  - gamma_L grad F'(q)) with P = 0 (chi constant) and no stiffness gradient this is Dw/Dt = -grad phi, the equation of a
  test body.
- S2 (relative velocity). A galaxy's centre of mass and the falling frame at the same place feel the same -grad phi of
  the large-scale field, so their relative velocity obeys d(dv)/dt = -H dv in comoving peculiar coordinates (the tidal
  term across the galaxy's sphere of influence reported), i.e. dv proportional to 1/a. Words: THE ACTION'S WIND IS NOT
  v_pec if S1 and S2 PASS (the cosmic clock frame is not at rest in the CMB frame where the galaxy is: it carries the same
  bulk flow, and the wind is the relative velocity left from decoupling, redshifted by 1/a); WIND IS v_pec if either fails.
  Reported, not graded: the decoupling-era baryon / cold-component streaming velocity of order 30 km/s at z ~ 1000 (a
  literature order of magnitude, not a lane number), redshifted to today; and the keep speed V_keep = r / t_H at which
  the crossing time of a readout radius equals the Hubble time.
- S3 (v -> 0 identity, the static law as a fixed point of the frame). With the charge's Newtonian field g_q (lap Phi_q =
  K q) and the Legendre field written, as in spherical symmetry exactly, g_chi = g_q / (1 - |g_q|/a0), the frame's net
  force -g_N - g_q + g_chi vanishes iff g = g_N + g_q solves the law g^2/(a0 + g) = g_N; equivalently g_q = g a0/(a0 + g)
  and g_chi = g.
- S4 (scalings, reported per cell in xfi1_cells.json): the deflection parameter gpar = G M_b/(a V^2), the deflection at a
  readout g_N r/V^2, the law's g r/V^2, V_f^2/V^2 with V_f^4 = G M_b a0, the frame's net pull of a fully displaced static
  phantom relative to inertia (|g_chi - g_q| r/V^2, which equals g_N r/V^2 in the static state by S3), the supply ratio
  rho_ph(r)/q_inf, and the crossing time r/V against t_H.
- S5 (no stagnation where the phantom is gone): along a steady streamline w^2/2 + phi - chi + gamma_L F'(q) = V^2/2;
  with the phantom removed (chi -> const) and phi < 0, |w| >= V up to the stiffness term: the frame is not stopped.
- Lean 4 (XFI1.lean, compile.txt exit 0, no sorry): S3's identity, the gpar and V_f scalings, the 1/a decay of dv, the
  v -> 0 limit statement (zero wind: zero advection of the phantom). XFI1_MUTATE.lean: a false variant inside each
  theorem; must fail to compile (exit != 0, an error inside each theorem).

## Stage B: the solve (xfi1_hydro.py; diff against XF1's xf1_hydro.py committed as xfi1_hydro.diff)

The XF1 lineage, axisymmetric (ln r, theta), code units a (the body's Hernquist scale), V, q_inf, with XF1's stiffness
fluid q and its signed tracer s (the static phantom, advected with the frame; physical charge q + s). Changes from XF1,
and only these:
1. No host: x_e = 0, the far field is the cosmic frame (q -> q_inf, w -> -V z^, P -> 0 [OS]).
2. The force kernel is the nonlinear one (XF1's was the linear response about the host state, invalid at x_e = 0):
   g_q from the multipole field of dq = q - 1 + s (XF1's xf1_field.Multipole, l <= 24), evaluated on the radial faces,
   g_chi = g_q/(1 - |g_q|/a0) on each face, net extra force on the frame g_chi - g_q (charge gravity plus Legendre force),
   face-averaged to the centroids. |g_q|/a0 is capped at 0.999; the number of capped faces is logged. This QUMOND-type
   closure drops the curl part of the AQUAL constraint; it is exact for the spherical static start.
3. The body: Hernquist, gravity G M_b/(r + a)^2 radial, analytic on the faces.
4. HEDGEHOG start: s = the law's static phantom of the Hernquist body, built shell by shell from the enclosed phantom
   r^2 g_q(r)/G (so the static readout equals the law on the grid to rounding), q = 1, w = -V z^ uniform. UNIFORM start:
   s = 0, q = 1.
Kept from XF1: HLL fluxes, minmod, RK2, transmit inner boundary, wind-in / outflow outer boundary, the stiffness
p = q^2/(2 M^2) on q only with M = V/c_s(q_inf), c_s^2 = 2 pi G L*^2 q_inf (L* floor 21.68 / 22.85 pc), checkpoint on
SIGTERM and resume, RSS guard, one thread.

Inputs (frozen; assumptions, not fits): Hernquist bodies log M_b = 8.5, 9.0, 9.5 (dwarfs) and 10.8 (Milky-Way-mass
control) [OS: resolved profiles], disc scale lengths R_d = 1.0, 1.4, 2.0, 3.0 kpc (SPARC-like, chosen, not fitted),
Hernquist a = 0.695 R_d (same 3D half-mass radius as the exponential disc's 1.678 R_d). Readout radii (the rotation-curve
radii) r = 2, 4, 6 R_d. Speeds v = 50, 150, 300, 600 km/s [OS: 600 added]. The incoming charge q_inf = 5.41 x rho_b,
rho_b = omega_b rho_crit,100 with omega_b = 0.0224 (3.36e-8 Msun pc^-3, both footings); reported bracket q_inf x 200.
Grid: r_in 0.05 a, r_out 30 a, coarse dln 0.05 / 80 theta cells, medium 0.025 / 160; t_end 60 a/V (twice the outer
radius, so every initial upstream element has crossed the readout spheres), snaps at 0.8 ... 1.0 t_end.
Run list: HEDGEHOG coarse for every (mass, v, footing) cell (32 runs); UNIFORM coarse at v = 150 for every mass and
footing (8, reported); medium HEDGEHOG for log M_b 9.0 at 150 km/s and 10.8 at 600 km/s, both footings (4); the
v -> 0 holds (no wind, HEDGEHOG) for every mass and footing (8); the twins below; KA_XF1 (1). At most 4 processes, nice 10.

## Readout and grade (xfi1_grade.py -> xfi1.out, xfi1.json)

At each readout radius, the sphere-averaged inward radial acceleration of a test body, g_dyn = g_N + <g_dq,r> (matter
couples to the metric only, so the gravity of the charge, not the Legendre force, is what a star feels). g_static = the
law g(g_N) at that radius (for an isolated galaxy the static state and the isolated law are the same, so XF1's F is not
defined; it is not used). D = log10(g_dyn/g_static); retained fraction R = (g_dyn - g_N)/(g_static - g_N), swept
fraction S = 1 - R. Up / side / down hemispheres reported. Steadiness: if D moves by more than 0.01 dex over the last 20 %
of the run, the run is NOT STEADY and graded on the envelope end that retains the most phantom.

Per cell words: KEEPS (D >= -0.03 dex at every readout radius: inside half the SPARC rms of 0.056), SWEPT NEWTONIAN
(S >= 0.90 and D < -0.10 dex at every readout radius), PARTIAL otherwise (with the numbers).

Footing verdict, from the dwarf cells (log M_b 8.5, 9.0, 9.5) at v = 150 and 300 km/s (the kill line [OS] adopted: a
dwarf at 150-300 km/s more than 0.10 dex below the static law):
- ISOLATED DWARF SWEPT NEWTONIAN: all six cells SWEPT NEWTONIAN.
- ISOLATED DWARF KEEPS ITS HALO: all six cells KEEPS.
- PARTIAL: anything else, with the line stated.
- NOT EVALUABLE: a known answer below fails, or more than 1 % of faces are capped in any graded run.
The 50 and 600 km/s cells and the Milky-Way-mass control get per-cell words, reported beside the verdict.
Convergence: coarse -> medium must change D by <= 0.02 dex at every readout radius of the two medium cells, or those
cells read NO VERDICT and the footing verdict is PARTIAL at most.

These words grade the LITERAL wind (the frame at rest in the CMB frame, the galaxy moving at v_pec), which is how
PAPER70 and XF1 posed the limit. They are read together with Stage A's wind words: if THE ACTION'S WIND IS NOT v_pec,
the graded sweep is the answer to the question as posed, and RESULT.md must say that the action does not pose it.

## Known answers (each must pass, or the lane is NOT EVALUABLE)

- KA1 [OS] v -> 0: the no-wind HEDGEHOG holds reproduce the static law at every readout radius to <= 1e-3 dex at t_end,
  every mass and footing; the static start's readout reproduces the law to <= 1e-4 dex.
- KA2 [OS] XF1's hosted row from XF1's own code: rerun XF1's run B1_canonical_r0_V1_transmit_hedgehog_coarse_d10 (Coma
  UDG DFX1) with XF1's files byte for byte (sha256 printed; the only change is the folder its output goes to) and
  reproduce its stored snap_04.npz to max |diff| <= 1e-12 on q, u, v, s, hence its printed "eps sphere +3.505e-04 ...
  swept 0.9998" (the 99.86-100 % downstream sweep).
- KA3 gravity off and charge off (M_b = 0): the uniform wind holds to 1e-2 on coarse (XF1 KB3's line).

## Wrong twins (each must bite)

- T1 [OS] advection off (the flux terms of q and s zeroed, so the charge is not carried by the frame): at v = 150 for
  every mass and footing it must remove the sweep, D >= -1e-3 dex at every readout radius. Bites if it flips the cell
  words that the true runs give (if the true runs already read KEEPS, T1 has no power and is reported NO POWER).
- T2 the charge's own gravity dropped (phi sourced by the baryons only; the frame force -g_N + g_chi): the v -> 0 hold of
  log M_b 9.0 must FAIL KA1 by more than 1e-2 dex on both footings (the static law is no longer a fixed point).

## Priors (frozen)

- P1: S1 and S2 PASS: THE ACTION'S WIND IS NOT v_pec; V_keep of order 0.1-1 km/s, far above the redshifted streaming
  speed (of order 0.03 km/s), so in the action's own wind the isolated galaxy keeps its phantom.
- P2: on the literal wind, every dwarf cell at 150 and 300 km/s is SWEPT NEWTONIAN (S >= 0.99), both footings: the
  incoming charge is 1e-4 to 1e-6 of the phantom density at the readouts and the frame is not stopped (S5).
- P3: the 50 km/s dwarf cells and the Milky-Way control at 50-150 km/s are the most likely PARTIAL, by gravitational
  focusing (gpar of order 1 to 50), not by a held frame.
- P4: XF1's restatement "marginal at Milky Way mass, not at all for dwarfs" is consistent with the solve in sign.

## Outputs and conventions

xfi1_stageA.py/.out/.json, xfi1_cells.py/.json, xfi1_hydro.py (+ xfi1_hydro.diff), xfi1_ka_xf1.py, xfi1_runlist.py,
xfi1_run_all.py, logs/, parts/<run>/{snap_04.npz, done.json}, xfi1_grade.py, xfi1.out/.json, XFI1.lean,
XFI1_MUTATE.lean, compile.txt, compile_MUTATE.txt, run_commands.txt, RESULT.md; anything decided after a number in
AMENDMENTS.md marked POST HOC. Commit with explicit paths, never push from this lane. Adopts nothing.
