# QW5_FORMATION_CONT — REPORT: the shell-crossing stop characterized, two action-derived continuations, and the C6/BVP diagnosis

Lane qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT, wave 2026-12-12. Criteria
FROZEN_CRITERIA.md committed alone first (c6fb782dd6). Every number below is produced by
the six committed scripts in this folder from the read-only QW4_FORMATION core (imported
with its sha256 unchanged before and after every section) and the record inputs pinned in
SOURCES.md; the four section captures are qw5_crossing.out, qw5_continuations.out,
qw5_c6_bvp.out, qw5_twins.out and qw5_assemble.out. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 0. Words (mechanically assembled in qw5_assemble.out)

- **T1: CROSSING CHARACTERIZED (fold caustic of the charge-label map; field C^0; density
  divergence integrable; conserved content = label charge and enclosed charge) MODULO C4 and
  C5**, whose two frozen instrument sub-gates fail by construction (D2 in DEPARTURES: the
  C4 window lies inside the adaptive-dt floor grind, and the C5 caustic step is proportional
  to d_lambda). The physical characterization is measured, not assumed: see section 1.
- **T2(i): CONTINUATION EXISTS — MULTI-STREAM, PROVED MODULO the energy gate.** The flow
  passes the single-stream stop on both footings, the split stays the unique minimiser of
  the same functional and the crossing itself adds no energy drift (post-crossing
  6.5e-05); the absolute drift (1.512e-03) is above the frozen 1e-04 gate, so the word is
  scoped, not rounded up.
- **T2(ii): PRESSURE CHANNEL CONTINUATION EXISTS for c_s2 >= 6.5e-07 canonical /
  6.0e-07 alt** (c_s = 131 / 133 m/s), and **NO-GO (scoped) for the A-slot pressure family**
  (the metric-source channel cannot move the fold at all). The relabeling family is NOT
  excluded: it is the multi-stream rule in another bookkeeping (honest negative).
- **T4: C6 DIAGNOSED — not an ill-posed BVP, not a wrong BVP discretization.** The frozen
  BVP is well posed (nonzero BC determinant on 4/4 grids); its frozen FD discretization is
  under-resolved on the benchmark annulus (2.1e-03 relative at N_x = 961 against a converged
  Chebyshev collocation, order 1.3-1.6, dx = 0.375 at the outer edge against 1/eta = 0.55);
  and the C6 flatness is a window/Eulerian-diagnostic artifact (temporal sampling and
  reconstruction order are both excluded as causes). The frozen D-gates D2/D3/D6/D7 fail as
  written; the diagnosis does not depend on them.
- Check tally: crossing 6/8, continuations 7/10, C6/BVP 4/8, twins 1/1 (26 scientific checks
  plus the twins block); **QW5_FORMATION_CONT COMPLETE: 18/27 checks PASS**; every FAIL is a
  named, measured instrument or scope result, none is an instrument silence.

## 1. T1 — what the crossing is, exactly

**(a) The same event, reproduced.** Seven frozen runs, frozen configs, frozen engine
(sha256-anchored): all seven stop at SHELL_CROSSING with tau* = 134.4199 / 154.9558 /
75.3630 / 133.1150 / 53.2836 / 323.5038 / 194.7262, relative deviations from the published
values 2.1e-08 .. 2.7e-07 (the published table carries 4-6 digits; the reproduction is exact
to it). Contact pair (0,1) in 7/7.

**(b) The degenerating quantity** is the Jacobian of the charge-label map,
J = dX/dlambda: J_min = -6.24e-12 (R1) .. -1.65e-10 (R5) at the stop, i.e. zero to the
printed depth, always at the INNERMOST label pair - the fold sits on the inner material
edge, not in the interior.

**(c) It is a GENERIC fold, not a tangential kiss.** The relative velocity of the touching
pair at contact is dV = -8.084e-03 on R1 (|dV|/max|V| = 1.96e-02) and up to -0.349 (3.5e-01)
on R3; modal type GENERIC 7/7. The ~1e-12 contact DEPTH is the time-step resolution
(dX ~ dV dt at the 1e-8 dt floor), not evidence of grazing contact: the QW4 report's
"tangential contacts" reading is corrected here.

**(d) The approach law.** The frozen window (last 200 steps) gives alpha = 0.008-0.009 with
R2 0.24-0.32 - it FAILS, because that window lies entirely inside the adaptive-dt floor
grind: on R1, 544 steps at dt <= 2e-8 span only 1.1e-5 in tau, so tau has no resolving
power and the fit measures the grind. Over the last 200 steps with dt > 1e-7 the fit is
alpha = 1.000 with R2 = 1.000 on 7/7: the Jacobian vanishes LINEARLY in (tau*-tau) with an
approximately constant closing velocity - a generic fold with a definite finite closing
rate, not a numerical collapse. Both numbers are reported; the frozen gate is reported FAIL
(D2).

**(e) Coordinate caustic or physical singularity? (invariant test.)** The field acceleration
a(x) = -(1+Q)/x^2 + W'(p) stays bounded at the stop: max|a| = 8.6e-04 .. 1.29e-02, against
0.05, and its ratio to the tau = 0.3 tau_c value is 0.56-1.49 (<= 2) - the field does not
blow up. max|C| = 49.6-99.6, max|C_x| = 1.4-5.1, max|p| = 1.3e-05..2.8e-04: all finite. The
divergence is in the MATTER density: the local Jacobian profile J(lambda) above the contact
label gives J ~ (Delta lambda)^p with p = 0.12-0.59, so the density exponent is
beta = p/(1+p) = 0.11-0.37 < 1: the density divergence is INTEGRABLE and the enclosed charge
Q(x) stays continuous. The discrete step of a at the caustic is exactly d_lambda/x*^2
(1.05e-02 of max|a| at N_lambda = 240) and halves with d_lambda (2.21e-02 / 1.05e-02 /
4.84e-03 / 2.21e-03 / 1.03e-03 at 120/240/480/960/1920): it vanishes in the continuum, so the
field is C^0 through the event. Verdict: a FOLD CAUSTIC of the matter map (physical, not
removable by a chart change - two labels occupy one radius with different velocities), but
NOT a singularity of the field equations: no coordinate-independent scalar built from the
field solution diverges; the density and the tidal gradient diverge weakly (integrable).

**(f) What is conserved through it.** The label charge (each shell keeps dlambda), the total
charge (sum = 100.000000000000 exactly), and the enclosed charge as a function of position:
the single-stream labels and the multi-stream rank sum agree to 1.42e-14 over the bulk at
the stop. The label FUNCTION of lambda does not survive - that is what "the map loses
injectivity" means - but its integral does.

**(g) The stopping time is not a converged physical quantity** (this is the answer to the
parent's convergence question, and it is stronger than QW4's D14). The condition is
resolution invariant, but tau* is not: 119.4841 / 134.4199 / 154.5380 / 174.3835 / 189.4243
at N_lambda = 120/240/480/960/1920, increments per doubling 14.94 / 20.12 / 19.85 / 15.04
(not shrinking to zero); a linear fit in d_lambda gives tau*_inf = 181.30 (R2 0.860) while a
power law tau* = 116.571 d_lambda^(-0.1705) fits with R2 0.9934 and DIVERGES; and a
legitimate cell-centred relabeling of the same physical inner edge (lambda_i = (i+1/2)d_lambda
instead of (i+1)d_lambda) moves the stop to 162.62 (N = 240) and 190.60 (N = 960) - a 21%
shift at fixed resolution. The frozen tau* values are therefore DISCRETIZATION-CONVENTION
dependent; they must not be read as physical stopping times. The mechanism is measured: the
innermost shell's enclosed charge is 1 + d_lambda (41.7% of the baryon mass at N = 240,
5.2% at N = 1920), and that O(d_lambda), non-scale-invariant driver sets the near-marginal
differential infall of the inner pair. Named open step: a fold-tracking measure (zero of
min_lambda J on a continuum interpolant) plus a label-convention-independent inner boundary.

## 2. T2(i) — multi-stream superposition in the same action

**The argument (DERIVED-BY-HAND, same action).** The split functional F[C,Q] depends on the
charge only through the enclosed charge Q(x). In the multi-stream sector Q_tot(x) =
d_lambda * #{X_i <= x} (the sum over streams); variation of C gives the unchanged Euler
equation and the unchanged second variation (F minimised at fixed Q_tot), and variation of
the shell positions gives X_i'' = a(X_i) with the single-valued field
a(x) = -(1 + Q_tot(x))/x^2 + W'(p(x)), whose potential is -sum_i (1+Q_tot(X_i))/X_i d_lambda.
No new field, no new coupling, no new parameter: the crossing is an ordinary event because
the acceleration depends on position only.

**The run (MS-R1 canonical, MS-R2 alt; frozen ICs and dt rules, step cap 60000, wall cap
150 s).** The multi-stream engine reproduces the frozen trajectory before the crossing; the
first crossing occurs at tau = 156.4923 (R1) / 180.4009 (R2), i.e. +22.07 / +25.44 tau from
the frozen stops - the CIC force representation's convention shift, M0 FAIL, reported as the
same convention sensitivity as T1(g). Both runs then reach tau >= tau*_single + 1.0 with
no breakdown, crossings counted (52179 / 51780 events, mostly post-crossing chatter), split
residuals at the frozen solver tolerance (3.28e-07 / 2.72e-07 = tol), and second-variation
lambda_min = 3.908e-04 / 3.907e-04 at the first post-crossing state (M1, M4 PASS). The
material range at the end is [122.2, 185.3] (R1) and [134.4, 203.7] (R2): the charge keeps
expanding, no central focusing, and the outermost shell never turns around (turn = None), so
the V4-style separation from x_ta is NOT EVALUATED on both footings (M3 descriptive).

**Energy.** Multi-stream drift 1.512e-03 relative (E0 = -28.070 / -25.532), above the frozen
1e-04 gate (M2 FAIL). The decomposition shows the crossing adds nothing: pre-crossing
1.512e-03 (the same F-quadrature artifact as QW4's K-E1 3.318e-04, here 4.6x larger on the
solver-grid integral), post-crossing 6.531e-05 / 6.459e-05. Reported FAIL, not waived.

**Signed-delivery ledger at the record surface x_ta** (the local divergence-theorem form of
the G0b identity): all 240 shells cross x_ta outward before the stop, net delivered
Delta Q = -100.0 of lam_max = 100, inward crossings 0, identity residual 9.49e-15 on both
footings. (In this IC family the whole charge is outside the record radius by tau ~ 120, so
the local ledger measures OUTWARD delivery - it is not D_3; see section 5.)

**What limits it.** The finite-N force has an O(d_lambda) discontinuity at coincident pairs
and the post-crossing phase chatters (52179 counting events in 60000 steps, dt ~ 1e-4): the
flow is followed to the step cap, not to a physical end. Named fix: shell merging or a
smoothing length at coincident pairs (DEPARTURES D8). The continuation exists and is
stationary under the same action; its post-crossing numerical completion is the open step.

## 3. T2(ii) — the conserved-fluid pressure channel

**The declared family.** QW4_CHART_DENSITY's exact result is the anchor: for a conserved
fluid with m = M/(A R^2) the A-slot source is 2K n R^2 p_b with p_b = m rho' - rho; dust
(rho = c m) gives p_b = 0 identically; a tangential layer gives -2K n R^2 sigma. The channel
is declared with hypothesis H (the charge labels are comoving with that fluid), polytropic
p = c_s2 rho, and the symmetric two-cell force -(1/rho) dp/dx with the standard vacuum
free-surface condition (DEPARTURES D9: the first implementation had the wrong inner-edge
sign and was corrected before any threshold was read).

**Sign controls (P1 PASS).** Uniform density: interior max|a_p| = 1.08e-14 (zero to
roundoff); free surfaces carry the vacuum force (-4.32e-03 inward at the inner edge,
+1.801e-01 outward at the outer edge). Geometric rho ~ x^-2: interior a_p matches +2 c_s2/x
to 2.53e-04 relative. Prescribed decreasing cell volumes (rho increasing outward): interior
a_p = [-3.11e-04, -8.50e-05], inward, as the sign of the compression requires.

**The critical value (P2, P3 PASS; each footing separately).** Switched on at
tau_on = 0.8 tau*_frozen, from the frozen ICs. Scan at c_s2 in {1e-8, 1e-7, 1e-6, 1e-5,
1e-4, 1e-3}: at 1e-8 and 1e-7 the crossing still occurs at the frozen time; from 1e-6 upward
the run reaches tau* + 1.0 with J_min > 0. Bisection in the bracket gives
**c_s2_crit = 6.494e-07 canonical (bracket [6.04e-07, 6.49e-07]) and 6.043e-07 alt (bracket
[5.62e-07, 6.04e-07])**, i.e. c_s = sqrt(c_s2 a0 r_M) = **131 m/s canonical / 133 m/s alt**
(a0 r_M = 2.6434e10 / 2.9064e10 m^2 s^-2). At 10x the critical value: canonical
c_s2 = 6.494e-06 reaches tau = 135.434 with J_min = 9.789e-02 and density peak 1.903e-03;
alt 6.043e-06 reaches 155.957 with J_min = 1.112e-01 and peak 1.387e-03. So a pressure with
a ~130 m/s sound speed converts the inner-edge fold into a pressure-supported compression
with a finite density peak - a modest, physically ordinary value. The crossing is therefore
FRAGILE to pressure: the frozen reduction's stop is a property of the exactly pressureless
choice, not a robust physical endpoint.

**The A-slot channel is a scoped NO-GO (P4 PASS).** The exact rational shift is
2K r^2 p_b1 = 2*1*1*(7/4) = 7/2 at the record's planted values; the reduced acceleration
functional has no p_b argument (0 of 481 entries differ when p_b is switched on). The
pressure source shifts the slip (Psi'-Phi') only: no magnitude in this channel can move the
fold, which is fixed by the Q-contrast.

**The relabeling channel is NOT excluded (P5 FAIL, honest).** At the crossing instant the
swapped shells are coincident, so the energy jump is 0.000e+00; moreover rank relabeling
reproduces exactly Q_tot = d_lambda * rank, i.e. it is continuation (i) in another
bookkeeping. No no-go is claimed here.

## 4. T4 — the C6 diagnosis and the split BVP

**(a) Reproduction.** The frozen protocol (piecewise-linear reconstruction, 3 snapshots,
tau0 = 0.30 tau_c, delta = 0.02 tau_c) reproduces all six published numbers at the published
4-digit precision: 1.3029e-02 / 1.0249e-02 / 9.3849e-03 bulk and 3.5082e-01 / 3.5910e-01 /
3.5655e-01 wide at 120/240/480 (deviations 6.6e-06 .. 1.4e-04 relative; D1 PASS at the
achievable precision, DEPARTURES D5). The wide number is flat at 3.51e-01 through N = 960
and its worst point sits at x = 138.7 while the material span ends at 136.9 - outside the
material, an extrapolation/front-sweep artifact (QW4 D6, confirmed).

**(b) The temporal hypothesis is REJECTED (D2 FAIL).** The window holds 33/66/132 adaptive
steps at N = 120/240/480, not a handful; a same-window 9-snapshot 8th-order time derivative
(spacing 0.59) does not reduce the residual (1.2645e-02 vs the frozen 1.0249e-02 at 240).
The condition number of the estimator is not the issue: the 9-point formula is verified to
order 7.93 on sin(x) (D0 PASS).

**(c) The reconstruction-order hypothesis is also rejected at the frozen snapshots.** At
N = 240 the bulk residual is 1.0249e-02 (linear), 1.0323e-02 (cubic spline), 1.0731e-02
(global spectral): raising the order changes nothing, so the frozen number is not the
interpolant's truncation error.

**(d) What it is: a window/Eulerian-diagnostic artifact.** With a fixed dt = tau_c/2000, 9
aligned snapshots (nonuniformity 0.0) and an 8th-order time derivative over a 5x narrower
window, the bulk linear residual falls to 9.962e-04 / 5.194e-04 / 3.521e-04 at 240/480/960
(ratio 0.097 to the frozen 240; factors 1.92/1.48, so D3 FAILS on the second factor by
0.02). On that narrow window the reconstruction order now does collapse it: 1.0876e-04
(cubic) and 3.2105e-06 (spectral) at 240. So the frozen residual is set by the material-front
sweep across the snapshot window, with the piecewise-linear reconstruction as the floor
once the window is narrowed. The two local reconstructions agree at the finest resolution
(6.20e-02 relative on the bulk, 6.83e-04 on the wide grid; D4 PASS at 20%). Nothing in this
is a transport-law failure: with a spectral estimator on the narrow window the continuity
residual is 3.2e-06 and CONVERGED (240/480/960: 3.2105e-06 / 3.2989e-06 / 3.3285e-06).

**(e) The BVP is WELL POSED (D5 PASS).** The two independent solutions of the linearised
operator give a BC-pairing determinant of 24.90 (scaled 0.652-0.653) on all four grids; the
homogeneous problem with C(x_in) = 0 and C_x(x_out) = 0 has only the trivial solution (the
exact pair {1, x^3} gives det = 3 x_out^2 = 3.77e04). No operator/BC mismatch.

**(f) But the frozen FD discretization IS under-resolved (D6 FAIL) - a new measurement.** A
global Chebyshev collocation Newton solve on the same annulus converges by n = 80
(max|C| = 98.530793 on n = 80/160). Against it the frozen FD solution has errors 4.09e-02 /
1.70e-02 / 6.34e-03 / 2.13e-03 at N_x = 121/241/481/961 (orders 1.27 / 1.42 / 1.58, not 2).
The geo_grid spacing at the outer edge is dx = 0.375 against the solution's 1/eta = 0.55
scale length: the stretched grid is under-resolved exactly there. C1 (the frozen
manufactured-solution order test) used a UNIFORM grid on [0.3, 5] where this cannot appear,
and C4's multistart spread is a solver-consistency check, not an accuracy check. This is
the accuracy floor of every split-based number in this lane and of QW4_FORMATION's C4/C5
(~2e-3 at 961, larger at 481); no frozen number is regraded here.

**(g) Verdict.** Neither of the parent's two alternatives is the whole answer, and both
parts are decided: the frozen BVP is NOT ill-posed (exact determinant argument, 4/4 grids),
its frozen discretization IS partly wrong (under-resolved at the outer edge, measured), and
C6's flat number is neither temporal sampling nor reconstruction order but the material-front
sweep across the snapshot window of the Eulerian diagnostic. The transport law itself is
verified to 3.2e-06 with a spectral estimator on a narrow window.

## 5. G0b re-scoring (parent out-of-band; reporting only)

Frozen baseline, read-only from QW4_G0B_FLUX REPORT section 3 (commit cadf1c7f78):
**D_3 = 0.08570 canonical / 0.07770 alt against the frozen target 1** at the benchmark
(log10 M_b = 10.75, z = 0.3), with the corrected-flux identity verified at
I_corr/Delta Q = 0.9123-1.0068. **This lane does NOT move D_3, and says so plainly:** D_3 is
produced by the record's 2400-shell S-cos device (CSD1/FLD1/COL1), which this lane does not
re-run; the continuations here neither re-derive C_law/M_b (8.9683 / 9.8998) nor change the
delivered charge of that device. What this lane supplies instead, per footing and never
pooled:

- **Post-crossing admissibility of the same action**: the split remains the unique minimiser
  of F (lambda_min = 3.908e-04 / 3.907e-04) and the flow continues past the stop
  (M1 PASS, resid at the solver tolerance on both footings) - i.e. the "single-stream equation
  valid only up to the crossing" caveat (QW4_G0B_FLUX open step 3) is lifted in principle.
- **A local signed-delivery ledger at the record surface x_ta**: 240 outward crossings, 0
  inward, net -100.0 of lam_max, identity residual 9.49e-15 on each footing. This is the same
  divergence theorem as G0b's dQ/dt = 4 pi R^2 (N Rdot - J_r) + S, evaluated in the local
  system; it shows the continuation conserves the delivery exactly, not that it delivers
  more.
- **Conservation and target checks, per footing**: M2 (energy, 1.512e-03, FAIL at 1e-04,
  the crossing contributing 6.5e-05) and M3 (no turnaround analog; separation NOT EVALUATED).
- **What would move D_3**: a new 2400-shell S-cos run with the multi-stream continuation
  switched on before the crossing and the same donor/energy ledger - a named open step, not a
  re-reading.

## 6. What this changes, and what it does not

It changes the reading of QW4_FORMATION's stop from "formation stops at a physical shell
crossing" to "the single-stream reduction loses injectivity at a DISCRETIZATION-CONVENTION-
DEPENDENT time at the inner label edge; the field remains C^0; the same action continues
past it (multi-stream) and a ~130 m/s pressure removes it entirely". It does NOT say the
fitted profiles are reached (no turnaround analog; V4 still NOT EVALUATED), does NOT move
G0b's D_3, does NOT regrade C4/C5 of QW4, and does NOT adopt anything: the pressure
threshold is a property of a declared family, the multi-stream continuation is a numerical
realization of an action statement, and the C6 diagnosis identifies an instrument, not a
gate.

## 7. Remaining open steps (named)

1. **Continuum limit of the crossing time**: a fold-tracking measure (zero of min_lambda J on
   a continuum interpolant) and a label-convention-independent inner boundary; the present
   ladder does not converge (14.94/20.12/19.85/15.04 per doubling; linear and power-law
   extrapolations disagree).
2. **Multi-stream post-crossing completion**: shell merging or a smoothing length at
   coincident pairs (the CIC engine chatters, 52179 events in 60000 steps).
3. **Energy drift of the multi-stream flow**: the solver-grid F quadrature (1.512e-03 vs the
   frozen 1e-4 gate); a label-frame/comoving energy with a spectral quadrature.
4. **Pressure channel**: the declared family is comoving-fluid polytropic with a constant
   c_s2; an isothermal/stratified law, the layer-stress channel (QW4_CHART_DENSITY's
   -2K n R^2 sigma) and the anisotropic case are not run.
5. **C4/C5 re-solve with the Chebyshev collocation solver or an outer-edge-refined grid**
   (the frozen FD error is 2.1e-03 at 961).
6. **C6 replacement**: a comoving continuity diagnostic (no fixed Eulerian window), with a
   re-frozen gate.
7. **G0b**: a 2400-shell post-crossing run with the multi-stream continuation and the
   signed-delivery ledger (section 5).
8. **Physical matching**: BC1/BC2 sensitivity is untouched here (QW4 D1).

## 8. Hypothesis sets attached to the headline numbers

- Every dynamical number: benchmark mu = 198/Mpc (MKV1 CONDITIONAL), RGK1 node LMG = 10.75,
  ZG = 0.3, variant c through the record loader, frozen IC families E1/E2, BC1/BC2 closures,
  velocity-Verlet with the frozen dt rules, N_lambda = 240, N_x = 481 (production) unless a
  ladder says otherwise, no random draws (none are used).
- T1 invariant/exponent numbers: at the last admissible state of each frozen run, the
  frozen split field, x* = the inner solver-grid edge; beta = p/(1+p) from the local
  Jacobian profile over the six shells above the contact.
- T2(i) numbers: the CIC-deposited enclosed charge on the frozen solver grid (exact charge
  conservation), the same SplitSolver, step cap 60000, wall cap 150 s.
- T2(ii) numbers: hypothesis H (charge comoving with the conserved fluid), polytropic
  p = c_s2 rho with the exact cell-volume density and the vacuum free-surface condition,
  tau_on = 0.8 tau*_frozen, bisection in log c_s2; c_s conversion uses a0 r_M per footing
  (2.6434e10 canonical / 2.9064e10 alt m^2 s^-2) and nothing else.
- T4 numbers: the frozen C6 protocol and grids; the controlled protocol dt = tau_c/2000 with
  9 keys aligned to 2 dt; the BVP annulus [x_ta/25, x_ta] with Q = 100 (x/x_ta)^3 at the
  canonical eta = 1.812079; the collocation n = 20/40/80/160.
- Footings: every footing-dependent number is reported separately and never averaged;
  canonical and alt appear side by side in T1 (R1/R2), T2(i) (MS-R1/MS-R2) and T2(ii).
- Environment: python 3.13.9, numpy 1.26.4, scipy 1.14.1, darwin; peak RSS per section
  printed (crossing 2.55 GB, continuations 0.39 GB, C6/BVP 0.13 GB, twins 0.07 GB).

## 9. Fixed paragraph

These are statements about the record's dimensionless local system (THEORY.md scope) on the
adopted boundary closures, at the benchmark stiffness, for the declared initial-data
families and the declared continuation families. They say that the QW4_FORMATION
SHELL_CROSSING stop is a fold caustic of the charge-label map on the inner material edge;
that the field is bounded and continuous through it with an integrable density divergence;
that the stopping time is a discretization-convention artifact, not a physical time; that
the same action admits a multi-stream continuation that passes the stop and stays stationary
(energy scoped at 1.5e-03) and a comoving-fluid pressure continuation that removes the
crossing above c_s2 = 6.5e-07 / 6.0e-07 (131 / 133 m/s); that the A-slot pressure channel
cannot move the fold (scoped no-go); that the frozen C6 residual is a window/Eulerian
diagnostic artifact while the split BVP is well posed and its frozen FD discretization is
under-resolved at the outer edge. They do not say the fitted profiles are reached, do not
move G0b's D_3, adopt nothing and change no gate word. kappa = 1/2, 5.41 and L* stay
FITTED.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
