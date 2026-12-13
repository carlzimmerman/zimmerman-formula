# WAVE 5 — successor wave, 2026-12-12

Dispatched after wave 4 closed all 22 lanes (board: ../AGENTS_2026_12_11/WAVE_STATUS.md,
commit f1bc3ef2b5). Four physics lanes at the three concentration points + three
independent verification lanes. Every rule of ../AGENTS_2026_12_11/BRIEF.md applies in
full, with this wave's termination line:

    qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
    pooled; adopts nothing; changes no gate word.

Frozen-criteria-first applies to every lane below, including the verification lanes
(their frozen protocol is the criteria file). Lanes never edit sibling/done lanes
(read-only), never edit record files, never touch lakefiles.

## Physics lanes

### QW5_R5_SLIP — second-order slip inside (A)

The one mechanism class untried inside (A)'s own grammar (QW4_A1_CENTRES R5; its
exhaustion map is 21 rows with 14 REFUTED). Extend the static spherical eps-expansion
to second order with the slip coefficient sigma and the second-order fluid stress;
derive the second-order field equations exactly (sympy literal zeros + Lean
closed-form layer where algebraic). Decide whether the second-order sector adds an
independent radial degree of freedom that survives every constraint (SLP1's c = 0 at
first order is not enough at second: the question is whether a second integration
constant or source exists that the first-order result does not fix).

Frozen data lines, from A1 (never refitted): missing mass inside SLACS R_E = 1.88e11
Msun, inside R500 = 5.07e13 Msun, inside 2 Mpc = 2.27e13 Msun. The clock-sector route
is already REFUTED (mu_req >= 1.2e9 x MKV1's 198/Mpc and that mu freezes the carrier);
do not redo it.

Frozen outcomes:
- (a) R5 CARRIES MASS: a proved, non-fitted mechanism from (A)'s own metric/clock/
  multiplier/fluid slots that meets at least one frozen data line with all other
  gates intact;
- (b) R5 INSUFFICIENT / NO-GO: proof or an exhaustive bound over the slip family,
  with numbers;
- (c) OPEN with the exact named step.

No new fields. No fitting. Reference (read-only): QW4_A1_CENTRES/, QW4_SLIP_LIFT/,
QW4_CHART_DENSITY/, QW4_SYMCRIT_P/, closure_2026_12_11/SRA1_static_reduction_from_action/,
astra_63_push/CLOSURE.md.

### QW5_FORMATION_CONT — shell-crossing continuation

QW4_FORMATION stops at shell crossing in 7/7 runs (tau_stop 134.4199 R1 canonical,
154.9558 R2 alt, 75.3630, 133.1150, 53.2836, 323.5038, 194.7262; lambda_max = 100
except R7 = 50) and its frozen BVP check C6 FAILs to refine (residuals 3.508e-01 /
3.591e-01 / 3.566e-01 at 120 / 240 / 480). This is the formation-set normalisation
pain; no action-derived continuation exists in the lane as it stands.

Tasks:
1. Exact characterization of the crossing: which quantity degenerates (charge-label
   map Jacobian?), is it a coordinate caustic or a physical singularity (invariant
   test), what is conserved through it;
2. At least two action-derived continuations, each with numbers and a stationarity
   argument under the SAME action: (i) multi-stream superposition in the same
   action; (ii) the conserved-fluid pressure channel already derived in
   QW4_CHART_DENSITY (p_b = m rho' - rho; layer stress);
3. Or a scoped no-go for a named continuation family (each member excluded by an
   energy/Lipschitz argument);
4. C6 diagnosis: rerun the frozen BVP at 120/240/480/960 with two independent
   discretizations (e.g. finite differences + shooting/spectral); is the frozen BVP
   itself ill-posed (operator/BC mismatch) or was the discretization wrong; report
   convergence orders.

Frozen outcomes: CONTINUATION EXISTS (witness + numbers) / NO-GO (proof for a named
family) / OPEN (exact step).

### QW5_S2B_BUILD — build the weak space, don't cite Mathlib

Row S2b's floor (QW4_S2B_WEAK, O1-O9) named the missing pinned-Mathlib machinery.
Build it directly instead of citing it:
1. Construct the admissible space as a completion of C_c^inf(Omega) under the graph
   norm (custom Cauchy/completion construction; check what AbstractCompletion or
   uniform completion machinery IS available and use it with proofs, not as a black
   box);
2. Prove the dense embedding and the universal property the record needs;
3. Show the record's energy (exact density |grad u|^3/(a0+|grad u|)) is well-defined,
   coercive, weakly lower semicontinuous on the completion, and strictly convex;
4. Run the direct method: minimizer existence + uniqueness on the frozen domain
   (start 1-D exact, then the ball/cube where the construction extends).

Frozen outcomes: EXISTENCE+UNIQUENESS PROVED (scope) / PROVED MODULO one exact named
inequality / REDUCED (completion built, floor list sharpened to the single analytic
step). Lean-certified where algebraic; every theorem's #print axioms standard.

### QW5_MOVING_BRIDGE — CLOSURE step 4

QW4_MOVING_ACTION derived the moving spherical equations (covariant lift, captures
16/16; line-66 unpack bug repaired mid-lane) but did not formalize H1-H6 ->
Astra63.Unheld.snapshot (its own Departures D9). Task: state the bridge precisely as
a Lean structure/interface map; prove it on the frozen class (moving spherical,
P != 0, radial volume factor kept, boundary terms kept) OR deliver the exact residual
obligation with its signature. The certificate consumes: enclosed clock charge
evolution, T(R) >= 119 with T - 1 - q <= 1.04, x(R) >= 112, q <= 120, b = muR >= 200,
z'' >= (b^2 + 2/u^2) z, z'(0) >= z(0) > 0. Also re-verify the repaired covariant
script: fresh captures MUST cover control + the three frozen mutations (polarization
sign, dropped 2/r spherical factor, nonzero inner flux); never cite stale captures.

Frozen outcomes: BRIDGE PROVED (scope) / BRIDGE = ONE NAMED OBLIGATION (exact
statement printed) / NO-GO.

## Verification lanes (independent re-run; no edits to lane files)

Each verifies the claim against a fresh execution. Any DIFF is a finding: report it
with exact values, prominently, in VERIFY_REPORT.md. Never "fix" a lane — report.
All work in a scratch COPY outside the repo; never run scripts inside the committed
lane folders. Protocol frozen first, alone.

### QW5_VERIFY_NUM — numeric lanes

Lanes: GRID_RATIONALS, FORMATION, G0B_FLUX, CARRIER_BUILD, A4_HUD_JOIN, LENSING_HALF,
BOLTZ, A1_CENTRES, HCK1_JUNCTION.

Protocol fixes, per lane: the exact rerun command(s), the comparison rule (a number
matches iff it reproduces at the lane's printed precision; results JSON deep-equal
modulo timestamps/paths), and the audit of criteria-first ordering (git log: the
FROZEN_CRITERIA.md commit exists and predates any work product, alone). Deliverable:
VERIFY_REPORT.md with the table lane | number | reported | rerun | MATCH/DIFF, plus a
provenance section (commit hashes actually containing each lane's content, noting the
known shared-index sweeps), plus verify_results.json.

### QW5_VERIFY_LEAN_A — Lean lanes A

Lanes: S18_INTEGRATED, SYMCRIT_P, SLIP_LIFT, CHART_DENSITY, WLAW_LOCAL, S2B_WEAK,
S14B_DOMAIN. Rebuild from source in an empty scratch dir with the record lake folder
off LEAN_PATH (reuse each lane's own build script where committed); audit per lane:
exit 0; #print axioms on every theorem exactly [propext, Classical.choice,
Quot.sound]; non-standard axioms 0; zero sorry/sorryAx; declaration count matches the
lane's claimed count; twins fail on content and controls compile as claimed; anchors
unchanged. Diff against REPORT claims; every discrepancy reported.

### QW5_VERIFY_LEAN_B — Lean lanes B

Same protocol for: S12D_HELD, ELV1_CENTER, B7_NOVIKRUSAL, GAMMA_LIMIT, HEALTH_CONST,
CARRIER_BUILD, MOVING_ACTION, A1_CENTRES.
