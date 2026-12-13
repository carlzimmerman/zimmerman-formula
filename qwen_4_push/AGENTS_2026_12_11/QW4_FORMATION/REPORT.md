# QW4_FORMATION — REPORT

Lane qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION, wave 2026-12-11. Astra handoff
Task 3 (qwen_4_push/instructions_from_astra/01_TASKS.md section 3;
astra_63_push/THEORY.md "Decisive next run"). Criteria FROZEN_CRITERIA.md committed
alone first (a5cf645c36); every number below is produced by qw4_formation.py and
captured in qw4_formation.out (rerunnable from the repo root, command in the frozen
criteria section 10); provenance hashes of the read-only inputs are in
QW4_FORMATION_results.json. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11,
alt a0 = 1.1312e-10 m/s^2, judged separately everywhere.

Run tally: **QW4_FORMATION COMPLETE: 16/20 checks PASS.** The four FAILs (C6, K-E1,
K-E2nec, V4) are honest scoped results with measured mechanisms, not instrument
silence. Twins: T1 and T2 broke as required; K-E3 did not break, for a measured
physical reason (D9) that limits what the conservation evidence can certify.

## 0. Verdict words

- **FORMATION STOPS AT SHELL_CROSSING** — the primary E1 canonical run (R1) loses
  single-stream ordering at tau* = 134.4199 (step 6943; innermost label pair, contact
  depth |dX| = 2.60e-12 at X = 113.13). The condition is modal across all seven frozen
  runs (SHELL_CROSSING x7; tau* from 53.28 to 323.50 across scales and amplitudes).
  No run reached a turnaround-analogous epoch, so NONE of the six fitted static records
  was approached as an output: the fitted profiles **were not formed** by this route
  from the frozen independent initial data. CENTRAL_FOCUSING, SATURATION,
  ADMISSIBILITY_LOST and NUMERIC_BREAKDOWN never fired in any run. No action-derived
  continuation exists on the record, so the stop is final per the task rule.
- **EXISTENCE: PROVED MODULO analytic certification.** An admissible stationary split
  exists on the tested data: the astra explicit witness satisfies the record radial
  equation EXACTLY in rational arithmetic (C3, 7/7 identities), and a multi-start BVP
  finds ONE admissible split per footing on the physical benchmark annuli (C4:
  spread 2.90e-16, residuals 8.6e-14 / 8.2e-14, max|p| margins 0.9997). The
  analytic/direct-method certification is the named OPEN step (section 2, D3).
- **UNIQUENESS** of the stationary split at fixed Q is CITED from THEORY.md (the second
  variation int[(k')^2/eta^2 + W''k^2]dx/x^2 is strictly positive) and numerically
  CONFIRMED here (C5: lambda_min = 2.448e-4 canonical / 2.447e-4 alt, against the
  1e-6 gate; 200/200 seeded perturbations positive on both footings). It is not
  re-proved.
- **NO-GO (scoped)** applies to exactly one inference: a successful fixed-time fit
  cannot certify transport, and nothing in this lane comes close to certifying G0b.
  The transport/flux identity remains owned by sibling lane QW4_G0B_FLUX (absent at
  runtime; D2).

## 1. The frozen question

Decide whether the fitted profile can actually FORM: prove existence of the split
separately from uniqueness; derive shell and energy balance with moving boundaries and
varying mu (phantom counted once, kept); evolve INDEPENDENT initial data through
formation via the charge-label reduction, stopping at loss of admissibility unless an
action-derived continuation exists; use the six fitted profiles (compensated_results.json)
ONLY as comparison outputs. A snapshot-initialized run supplies no formation history and
cannot close G0b — no run in this lane initialized on any snapshot.

Benchmark inputs (record-pinned, asserted in-script): mu = 198/Mpc (MKV1 CONDITIONAL
constant-stiffness benchmark); RGK1 node LMG = 10.75, ZG = 0.3, variant c through the
record's own loader; per footing canonical r_M = 2.824006e20 m, x_ta = 112.124742,
R = 1.026156 Mpc, b = muR = 203.179, eta = 1.812079; alt r_M = 2.568862e20 m,
x_ta = 123.272717, R = 1.026252 Mpc, b = 203.198, eta = 1.648361. Record inequalities
x >= 112 and muR >= 200 asserted before use. kappa = 1/2, 5.41, L* FITTED; P14/P16
postulates; nothing here derives them.

## 2. Existence, separately from uniqueness

**(a) Exact nonvacuous witness (C3, PASS).** The astra explicit example
(02_EXPLICIT_WITNESS.md: b = 200, x = 112, T = 120, delta = 1, p = 1/(b^2 x^2 + 1),
z = -u^2 + u^3/4, C = q - u z, Q = C + x^2 u^2 p) was verified in EXACT rational
arithmetic (fractions.Fraction, polynomial identities in u demanded ZERO): the record
radial equation in s-form C''(s) + 2C'(s)/u = -b^2(Q-C)/(1-|p|) (MOVING_CRITERIA H3)
has residual coefficients [0, 0, 0]; h + b^2 S = 0; p/(1-p) = 1/(b^2 x^2) exactly
(1.99298469387755086e-09 both sides); |p| < 1; h >= 2 on the interval; C > 0 at the
inner face (C = 118.922374); Q(u=1) = T - 1 = 119 exactly. This is a NONVACUOUS
admissible split on the annulus s in [0, 1/25], independent of the fitted grid: the
admissible class the variational problem ranges over is NOT empty, and it contains
explicit solutions of the record equation.

**(b) Existence on the physical benchmark annuli (C4, PASS).** For the cubic
uniform-density charge Q(x) = 100 (x/x_ta)^3 on [x_ta/25, x_ta] at each footing's
benchmark eta, three independent starts (homotopy from C = 0; linear guess; seeded
random perturbation) all converged to ONE split: pairwise spread 2.90e-16 relative,
residuals 8.57e-14 (canonical) / 8.19e-14 (alt), max|p| = 3.18e-4 / 2.63e-4 (margin
to the subcap 0.9997). Solver: damped Newton on the frozen second-order FD operator
with gamma: 0 -> 1 homotopy, validated independently by C1 (manufactured solution,
second-order convergence ratios 4.01/4.01, err(1604) = 2.262e-08 < 1e-7) and C2
(vacuum: Q = 0 returns C = 0 at roundoff).

**(c) Direct-method sketch (tagged DERIVED-BY-HAND; certification OPEN).** On a finite
annulus with fixed admissible boundary data: the admissible class is nonempty by
(a)-type constructions; F is convex in C_x (positive quadratic) and convex in C
through W composed with the affine map C -> (Q-C)/x^2 (W'' > 0); W(p) -> +infinity as
|p| -> 1 makes the potential term a barrier enforcing the strict subcap on minimizing
sequences; coercivity in the kinetic term plus the barrier gives a bounded minimizing
sequence in the graph norm; weak lower semicontinuity yields a minimizer; the Euler
equation follows in the weak sense and bootstraps to a smooth interior solution under
the stated regularity. Steps NOT discharged here (named OPEN): uniform coercivity
constants up to the closed annulus, rigorous preservation of |p| < 1 (strictness at
the boundary faces), and the full functional-analytic control needed for a Lean
statement. No Lean ships in this lane (D3); the analytic certification is the first
open step for the next wave (it is also CHAIN.md step 5's existence clause).

**(d) Second variation (C5, PASS).** Discretized delta2 F on the C4 solution fields:
lambda_min = 2.447744e-04 (canonical) / 2.447286e-04 (alt), against the 1e-6 gate
(W'' scale 1.001 printed beside); 200/200 seeded random carrier perturbations positive
on both footings (worst +3.409e+01 / +2.522e+01). Honesty note carried in the .out
reading: the random-draw evaluation shares the matrix assembly with the eigenvalue
check (cross-consistency, not independent quadrature); GL7 per-cell quadrature was
used because GL3 aliased the consistent mass matrix indefinite (fixed pre-commit;
D10). Uniqueness of the stationary split at fixed Q therefore holds on the tested
data, citing THEORY.md for the general statement.

**(e) Regular-center density vanishing (supports BC1, DERIVED-BY-HAND).** With
C(x_in) = 0 and the subcap enforced, near a regular center the enclosed charge is
O(x^3), the EL source is O(x^3), and the homogeneous solutions {1, x^3} plus the
subcap force C -> 0 with C_x = O(x^2); hence the kinetic density (C_x)^2/(2 eta^2 x^2)
= O(x^2) -> 0 and, since p = O(x), the potential density x^2 W(p) = O(x^4) -> 0. The
functional density L(x) -> 0 at a regular center, so the INNER boundary work term in
the energy identity vanishes under BC1. (Outer-edge work is kept explicitly.)

## 3. Shell and energy balance with moving boundaries and varying mu

**Derivation (the deliverable of sub-question (b)).** Let the material domain be
[x_1(tau), x_2(tau)], its edges riding the innermost/outermost shells, with velocities
V_1, V_2. F(tau) = int_{x1}^{x2} L dx, L = (C_x)^2/(2 eta^2 x^2) + x^2 W(p),
p = (Q-C)/x^2, C solving the frozen Euler equation at every tau (stationary), eta
possibly time-dependent. Then, by Leibniz and stationarity of C:

    dF/dtau = int_{x1}^{x2} W'(p) Q_tau dx  +  L(x_2) V_2 - L(x_1) V_1  +  (dF/deta) etadot,

where the carrier-variation piece vanishes because the direction k = C_x tau is
ADMISSIBLE: BC1 holds the inner boundary VALUE constant in tau (so k(x_1) =
d_x(d_tau C) = 0 there) and BC2 holds the outer boundary DERIVATIVE constant (so
k(x_2) = d_tau C_x = 0 there); the envelope theorem gives dF/deta =
-int (C_x)^2/(eta^3 x^2) dx at stationarity. The enclosed-charge continuity in
shell-theorem form gives Q_tau = -V Q_x (the lower endpoint contributes nothing to an
enclosed integral), hence int W' Q_tau dx = -int W' V dQ = -int W'(p(X)) V dlambda
over the labels. The shell energy E_shell = sum [V^2/2 - (1+lambda)/X] dlambda obeys
dE_shell/dtau = +int W'(p) V dlambda (the gravitational pieces cancel against the
acceleration exactly, per label). Adding:

    d/dtau [ F + E_shell ] = L(x_2)V_2 - L(x_1)V_1 + (dF/deta) etadot,

so the conserved quantity WITH the work terms THEORY.md says are required is

    E_total = F + E_shell - int^tau [ L(x_2)V_2 - L(x_1)V_1 + (dF/deta) etadot ] dtau'.

The phantom is counted ONCE throughout (W once in F; W'(p) once in the shell
acceleration) — the THEORY.md formal check is kept, not corrected. Strict convexity at
fixed Q says nothing about the stability of Q itself (THEORY.md caveat honored: no
stability claim is made here).

**Measurements (committed, rerunnable).** Piecewise leg audit on R1 (printed under
K-E1 in the .out): the SHELL leg matches int W'(p) V dlambda to 2.823e-07 relative —
the continuity cancellation is verified in the simulation's own label frame; the F leg
disagrees by 3.320e-04 relative, which IS the total drift: the entire K-E1 shortfall
lives in the label-frame quadrature/interpolation of F, not in the physics legs.
Refinement ladder diagnostic: (n_lambda, n_x) = (480, 961) reduces the drift to
1.915e-04 (stop condition unchanged). K-E1 therefore FAILS its frozen 1e-4 gate at
the frozen settings (3.318e-04) and the verdict stands there (D7): the identity is
PROVED (derivation above) and numerically supported to the measured discretization
error, with the shell leg verified at 2.8e-07.

- K-E2 (varying mu, run R4, eta(tau) = eta0(1 + 0.3 sin(0.5 tau/tau_c)), work term
  INCLUDED): drift 3.107e-04 <= 1e-3 — PASS.
- K-E2nec (necessity control): dropping the mu work term changed the drift by 0.9x
  (< 10x gate) — FAIL. Mechanism measured (D8): in the screened regime
  dF/deta * etadot is an O(1e-4)-rate integrand comparable to the artifact floor; the
  frozen 0.3 amplitude was NOT raised afterwards. Necessity remains OPEN.
- K-E3 (TWIN, phantom double-counted in F offline from R1's stored scalars): did NOT
  break (shift 3.3x the gate). Mechanism measured (D9): the benchmark regime is
  screened (max|p| ~ 6e-5 along R1; consistent with the record's own turnaround bound
  p <= 1.14/112^2 ~ 9e-5), so W(p) ~ p^2/2 ~ 1e-9 densities make the counting
  convention numerically INERT here. Consequence stated per the frozen rule: the K-E
  checks discriminate flow/work bookkeeping errors (and do, at 2.8e-07 on the shell
  leg), NOT the once-vs-twice convention. The convention stays formally fixed per
  THEORY.md; no claim here tests it numerically.

## 4. Formation evolution of independent initial data (R1-R7)

Frozen independent ICs (criteria section 5): uniform-in-label thick shell between
a = R0/2 and R0, families E1 (V = H X, H = 0.9 x escape rate at the mean label) and
E2 (V = 0); lam_max = 100 declared O(1) before running (variant 50 in R7); scales
from the record benchmark cell per footing plus the frozen scan {0.5, 2.0} Mpc.
Quasi-static coupling: the split is re-solved at every step from the instantaneous
charge distribution; monitors frozen in criteria section 6. Results (qw4_formation.out):

| run | family | footing | R0 (x units) | lam_max | condition | tau* | steps | contact depth \|dX\| | contact X | pmax_end | drift_rel |
|---|---|---|---|---|---|---|---|---|---|---|---|
| R1 | E1 | canonical | 112.125 | 100 | SHELL_CROSSING | 134.4199 | 6943 | 2.60e-12 | 113.13 | 5.73e-05 | 3.32e-04 |
| R2 | E1 | alt | 123.273 | 100 | SHELL_CROSSING | 154.9558 | 7134 | 6.45e-12 | 124.38 | 4.74e-05 | 3.32e-04 |
| R3 | E2 | canonical | 112.125 | 100 | SHELL_CROSSING | 75.3630 | 4688 | 5.59e-12 | 55.71 | 2.73e-04 | 2.80e-05 |
| R4 | E1 mu-var | canonical | 112.125 | 100 | SHELL_CROSSING | 133.1150 | 6810 | 6.89e-11 | 112.59 | 5.56e-05 | 3.11e-04 |
| R5 | E1 | canonical | 54.633 | 100 | SHELL_CROSSING | 53.2836 | 5362 | 6.87e-11 | 59.58 | 2.77e-04 | 7.92e-04 |
| R6 | E1 | canonical | 218.534 | 100 | SHELL_CROSSING | 323.5038 | 8675 | 2.98e-11 | 207.99 | 1.32e-05 | 1.92e-04 |
| R7 | E1 | canonical | 112.125 | 50 | SHELL_CROSSING | 194.7262 | 9671 | 6.82e-12 | 113.26 | 2.84e-05 | 3.21e-04 |

All seven runs terminated at the SAME frozen admissibility boundary, always the
innermost label pair (0,1), always at contact depths 1e-12..1e-11 — TANGENTIAL
contacts: adjacent shells comoving to within roundoff-level separation differences,
not violent caustics. Read against the monitors: CENTRAL_FOCUSING never fired (no run
approached X < 0.05; E2's inner edge descended only 56.60 -> 55.71 over tau* = 75.36,
because the instantaneous split carries a finite fraction of the weight — at R3's end
W'(p) <= pmax/(1-pmax) ~ 2.7e-4 is comparable to the innermost shell's gravitational
acceleration (1+lambda_1)/X_1^2 ~ 4.6e-4, all from committed .out numbers and the
frozen IC formula); SATURATION never fired (max|p| stayed <= 2.8e-4 against the 0.995
gate across ALL runs and scales — the screened regime is the rule, not the exception,
matching the record's own p <= 1.14/x^2 turnaround analysis); ADMISSIBILITY_LOST never
fired (the split solved every step of every run, residuals <= 1e-9 class); carrier
monotonicity held everywhere except the planted experiments (cslope_min > 0 in the
run histories).

Mechanism (E1): expansion at 90% of the mean-label escape rate leaves low-charge
labels unbound (coasting) while high-charge labels are bound, decelerate and fall back;
falling-back outer shells converge onto the coasting inner ones and the single-stream
map X(lambda) ceases to be injective — the charge-label reduction is invalid beyond
tau*, and no action-derived continuation exists on the record, so the lane stops there
per the task rule. Mechanism (E2): quasi-statically adjusted infall with partial
polarization support; ordering is lost by gentle convergence of the innermost pair.
The scan shows the CONDITION is robust across scale (R0 from 54.6 to 218.5 x units),
footing (canonical/alt) and charge amplitude (50/100); only tau* moves (53.3..323.5),
and tau* itself is resolution-dependent (D14: 134.42 -> 154.72 under 2x refinement on
R1's config; the continuum limit of tau* is NOT established and is named open).

What this does NOT say: it does not say the fitted profiles are unreachable in the
full coupled dynamics — it says THIS reduction (single-stream charge labels, quasi-
static split, benchmark stiffness, adopted boundary closures, these IC families) breaks
at loss of ordering long before any turnaround-analogous configuration appears.
Post-crossing (multi-stream / violent-relaxation-type) physics is outside the reduction
and outside this lane. Nor does it touch FDP1 A1's prohibition territory: the stopping
here is ordered-comoving loss in a point-mass plus screened-polarization system, not
an inward redistribution claim.

**STV1 compatibility (required statement).** STV1 graded velocity-keyed stiffnesses
and found the clock HELD in bound systems (Delta_u ~ 0 there). This lane uses NO
velocity-keyed stiffness: mu is spatially uniform (benchmark conditional), and the
clock motion evolved here is confined to the transport phase — precisely the transient
DJN1's switch_on_carrier describes (charge flows in with a moving, non-falling clock).
The evolution neither grades nor assumes anything about the held end-state; it asks
whether dynamics can REACH such states, and reports that the single-stream route stops
before arriving. If a future action lets clocks stream through bound systems, STV1's
grade changes and this lane's inputs would need re-freezing; nothing here depends on
that.

## 5. The six fitted profiles as outputs only (V4)

V4 compared each frozen run's turnaround analog against the six static records' x_ta
(band 10%, per footing, never pooled). RESULT: **NOT EVALUATED for all six rows** —
every same-footing run terminated at SHELL_CROSSING before any expansion-to-collapse
turning point of the outer shell occurred (turn = None in all seven runs; conditions
listed per row in the .out). ok = False by the frozen rule (a pass would require at
least one run inside the band on BOTH footings). Measured separations: none exist to
report; the honest content of V4 is the absence of a comparable epoch.

Stated explicitly, as the task requires: (i) no run initialized on any snapshot —
initial data came only from the frozen independent families; (ii) even a hypothetical
pass here would certify nothing about transport; (iii) G0b (dQ/dt = 4 pi R^2 (N Rdot -
J_r) at moving turnaround, donor debits matched to recipient gains, joint grading of
donors/recipients/overlapping hosts per CLOSURE.md section 1 step 4, the 91-93% summed
volume overlap warning) belongs to sibling lane QW4_G0B_FLUX, which had landed nothing
at runtime (D2). This lane supplies to that effort only two structural inputs: the
existence/uniqueness results of section 2 (a stationary split to be approached exists
on the tested data) and the stopping structure of section 4 (the single-stream route
loses ordering before turnaround analogs appear, at the benchmark stiffness).

## 6. Controls, twins and failing mutations (summary)

| item | result | number (threshold) |
|---|---|---|
| C1 manufactured-solution order | PASS | ratios 4.01/4.01 ([3,5]); err(1604)=2.26e-08 (<1e-7) |
| C2 vacuum | PASS | max\|C\|=0 (<1e-12) |
| C3 exact witness | PASS | 7/7 rational identities (zero residuals) |
| C4 multi-start existence | PASS | spread 2.90e-16 (<1e-8); resid 8.6e-14 (<1e-9); both footings |
| C5 second variation | PASS | lambda_min 2.45e-04 (>1e-6); 200/200 draws positive |
| C6 continuity reconstruction | **FAIL** | BULK residuals 1.30e-02/1.03e-02/9.39e-03 monotone BUT factors 1.27/1.09 (<1.5 per doubling); wide-grid numbers 0.35 dominated by a located front-sweep artifact (D6) |
| C6b solver-grid trajectories | PASS | divergence 3.876e-04 (<0.112 = 1e-3 x span) |
| K-E1 identity, constant mu | **FAIL** | drift 3.32e-04 (>1e-4); shell leg 2.82e-07 rel; ladder 1.92e-04 at (480,961) (D7) |
| K-E2 identity, varying mu | PASS | drift 3.11e-04 (<=1e-3) with the mu work term included |
| K-E2nec necessity | **FAIL** | ratio 0.9 (<10) (D8) |
| V-R1..V-R7 terminations | PASS x7 | named condition, no breakdown (table section 4) |
| V2-control planted crossing | PASS | fired at planted step 4686 (E2 schedule; marker fallback D12) |
| TWIN T1 detector off | BROKE (required) | ran to STEPCAP 18744 past the plant; audited inversion tau=75.363 |
| V3-control planted negative carrier | PASS | LOSS_OF_POSITIVITY at planted step 195 (min dC=-3.73e+01 < -4.63e-07) |
| TWIN T2 gate relaxed | BROKE (required) | passed the plant; natural stop at 1666 |
| V4 six-profile comparison | **FAIL** | NOT EVALUATED on all six rows (section 5) |
| TWIN K-E3 phantom double-count | did NOT break | shift 3.3x gate; screened-regime inertness (D9) |

First kill: none fired against the lane itself; the four FAILs are the scoped findings
above. Every twin that was expected to break either broke (T1, T2) or was shown inert
for a measured physical reason with the vacuity named (K-E3, D9) — no twin quietly
passed.

## 7. Remaining open steps (named, for the next wave)

1. **Analytic/Lean certification of existence** (direct method; the OPEN step behind
   the PROVED MODULO word; CHAIN.md step 5's existence clause). Section 2(c) lists the
   undischarged controls.
2. **Physical matching**: sensitivity of every result here to the adopted outer closure
   BC2 (and to BC1's value choice); THEORY.md names physical matching OPEN (D1).
3. **Continuum limit of the stopping time tau***: resolution dependence measured
   (134.42 vs 154.72 at 2x refinement); condition stable, tau* not (D14).
4. **Post-crossing continuation**: whether an action-derived multistream continuation
   exists that carries the single-stream data to turnaround-analogous configurations —
   none is on the record; this is the precise fork between "formation stops" and
   "formation reaches".
5. **mu-work necessity** at finer discretization or a re-frozen larger amplitude (D8).
6. **F-leg quadrature artifact** below the identity gate (or an artifact-controlled
   quadrature with a re-frozen threshold) (D7).
7. **Bulk continuity diagnostic convergence rate** (factors 1.27/1.09 < 1.5; the
   Eulerian diagnostic grid, not the transport, floors it; D6) — or replacement by a
   comoving diagnostic.
8. **G0b transport grading** (donor/recipient/overlapping-host joint budgets, flux
   identity at moving turnaround): sibling QW4_G0B_FLUX ownership; this lane's section
   5 inputs are what it consumes.
9. **Cosmological completion**: expansion term, gamma, Lambda and background matching
   were excluded by THEORY.md's scope; formation from genuinely cosmological initial
   data (rather than the declared mechanical families) remains untouched here.

## 8. Hypothesis sets attached to the headline numbers

- Every dynamical number: benchmark mu = 198/Mpc (MKV1 CONDITIONAL), RGK1 node
  LMG=10.75/ZG=0.3/variant c loader values, frozen IC families/scales/amplitudes of
  criteria section 5, quasi-static splitting, BC1/BC2 adopted closures, velocity-Verlet
  with the frozen dt rules, N_lambda=240/N_x=481 production resolution, seed 20261211
  (unused by dynamics; used only by C4/C5 draws).
- Existence numbers: exact rationals for C3 (no floating point entered any proved
  inequality); C4/C5 carry their solver tolerances and quadrature orders in the .out.
- Energy numbers: phantom counted once; work terms as derived in section 3; the
  drift metric is relative to max(|E_total(0)|, 1) with |E_total(0)| = 28.123 on R1.
- Footings: canonical and alt computed, reported and compared SEPARATELY at every
  step; no pooling anywhere in this lane. Environment: python 3.13.9, numpy 1.26.4,
  scipy 1.14.1, darwin; peak RSS 550.6 MB; wall 59.0 s for the full suite.

## 9. Fixed paragraph

These are statements about the record's dimensionless local system (THEORY.md scope:
fixed point baryon mass, spatially uniform mu > 0, gamma = 0, no expansion term,
smooth interior fields, one-sided limits at the edges) on the adopted boundary
closures, at the benchmark stiffness, for the declared initial-data families: they say
that an admissible stationary split exists and is unique on the tested data, that the
moving-boundary/varying-mu energy identity holds to the measured discretization error
with the phantom counted once, that the single-stream charge-label evolution from
independent data loses ordering by tangential shell contact before reaching any
turnaround-analogous configuration, and that the six static records were therefore not
approached as outputs; they do not say the full coupled dynamics fails to form such
configurations, say anything about post-crossing physics, adopt anything, or change
any gate word. kappa = 1/2, 5.41 and L* stay FITTED.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
