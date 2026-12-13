# QW4_CARRIER_BUILD · FROZEN CRITERIA (committed alone, before any script, number, Lean file or build output exists in this folder)

Carl's decision context (2026-12-11): CLOSURE.md section 1 names the next deliverable as **one dynamically
admissible profile**; the six-case fit is a numerical target whose positive held-carrier interpretation is
excluded (Supply.lean `Astra63.all_inner_amplitudes`, `Astra63.static_drop`, FDP1 A1/A2). This lane executes
section 1 steps 1–2 plus the held-equation compatibility test of step 2's first clause. Information only;
adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, reported separately everywhere.

## Scope (frozen)

IN: (1) endpoint-inequality control reproduction on the six static records; (2) build ONE enclosed-carrier
profile chosen carrier-first (zero central mass, nonnegative density, nondecreasing enclosed mass on the
entire radial grid), invert the held split to the apparent profile, test the endpoint inequality and every
mass bin and variant on both footings, reject on any negative shell including between knots; (3) test the
held equation rho = rho_0 - (m/K)(Phi - Phi_0) with its boundary data for compatibility, stopping the held
branch with numbers if incompatible. FDP1 A1 (matter-frame charge gain forbidden for any W; Eulerian path
not decided by sign) is cited, not re-derived.

OUT (named for the next wave): G0b moving-R3 flux balance (CLOSURE step 3); spatial donor allocation and
overlap budgets (step 4); regrading the six W1 CENTRAL scores for the candidate; any Lean certificate
(no algebraic claim in this lane warrants one beyond what Supply.lean/FDP1A2.lean already certify);
extended-source baryon profiles (no committed baryon profile exists at these nodes — listed as missing
input, see DEPARTURES).

## Read-only inputs (pins recorded in SOURCES.md at run time)

- astra_63_push/CLOSURE.md (6d19b7f2a9) — question, inequality, stored deficits.
- astra_63_push/compensated_results.json (74fbabafbb) — six static records at log10 M_b = 10.75, z = 0.3.
- astra_63_push/compensated.json (74fbabafbb) — four mass-bin log cuts, shell edges, tenths_of_XMb rows.
- astra_63_push/Supply.lean (74fbabafbb) — carrier definition, box hypotheses, inner-amplitude no-go.
- astra_63_push/ONE_SHOT.md (74fbabafbb), AUDIT.md (24b957ae51), THEORY.md (fbb4b0d5be), LENSING.md (f700a12b4a).
- closure_2026_12_10/FDP1_field_depletion_cost/A2/RESULT.md (35a2a6c817) + FDP1A2.lean (3d321cf948).
- closure_2026_12_10/FDP1_field_depletion_cost/A1/RESULT.md (cc11a8aa1d).
- closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py (2b49fa87e9) + rgk1_layout.npz
  (2b49fa87e9) — node machinery, read-only, for evaluating the fitted apparent profile on any radial grid.
- qwen_4_push/AGENTS_2026_12_11/BRIEF.md (1fbf00cdc6), instructions_from_claude/01_OPEN_QUESTIONS.md A2 (2e87fa3096).

## Frozen definitions (exactly as in CLOSURE.md section 1 and certify.py `static`)

Units: masses in M_b (baryon) units, radii in r_M = sqrt(G M_b / a0); u = r/r_M; x = r_ta/r_M.
Point-baryon split (the hypothesis set of the six stored records): apparent total mass T at radius u with
enclosed source Y = T^2/(T + u^2); forward law T(Y,u) = (Y + sqrt(Y^2 + 4 Y u^2))/2; implied enclosed
carrier C = Y - 1. For a node pair (0.8 x, x): A = T(0.8 x), B = T(x);
y = max(1, A^2/(A + 0.64 x^2)); required B >= R(y,x) := (y + sqrt(y^2 + 4 y x^2))/2
(solving B^2/(B + x^2) >= y); deficit = R(y,x) - B_stored. Holding A fixed is the CLOSURE prescription.

Dense radial grid per cell: u-values = sorted union of linspace(1e-6*x, 4*x, 4001) and the feature radii
{0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.0} * x (turnaround multiples of compensated.json shell_edges) and
the endpoint radii {0.8 x, x}. Per cell between consecutive nodes u_i, u_{i+1} the carrier density is
taken uniform: rho_i = 3 (C_{i+1} - C_i) / (4 pi (u_{i+1}^3 - u_i^3)); enclosed mass C is rebuilt by exact
cumulative integration of those uniforms. Negative shell := any rho_i < -1e-15 (float-noise tolerance;
anything below rejects, between knots included). Regular core := C(first node) <= 1e-12 and rho finite on
the first ten cells (<= 10 x max rho, descriptive).

Candidate repair (frozen rule, the "minimal admissible profile"): compute the fitted apparent profile
T_fit(u) = 1 + M3(node, u) + w_bin_sum * X on the dense grid, with w_bin_sum from the compensated table
row for the cell's mass bin (sums 1, 1, 1, 0.8 in tenths-of-X Mb units; X from the rgk1 node), debit
EXCLUDED (hypothesis set of certify.py `static`: "The debit starts at 1"; stated here as an assumption).
Implied fitted carrier C_fit(u) = T_fit(u)^2/(T_fit(u)+u^2) - 1. Candidate enclosed carrier:
C_rep(u) = running maximum of C_fit over [0, u] (least nondecreasing majorant; pointwise-minimal repair
that is nondecreasing, keeps C >= 0, and preserves every radius where C_fit attains its running max).
Apparent candidate profile T_rep(u) = T(1 + C_rep(u), u) by the forward law.

Endpoint cells (30 total, footings never pooled): the six frozen records (c|m|p x canonical|alt at
log10 M_b = 10.75 snapped to the rgk1 LMG grid, z = 0.3) plus 24 extension cells = 4 mass bins x 3 variants
x 2 footings at bin-midpoint log10 M snapped to the nearest LMG node (midpoints of the four intervals of
compensated.json log10_Mb_edges; requested and snapped values both printed).

Held-equation test (CLOSURE step 2 first clause): with Y = 1 + C_rep, solve the spherical Poisson equation
by quadrature, phi(u) = -int_u^U Y(v)/v^2 dv, U = 4x, gauge phi(U) = 0; reference data (rho_0, phi_0) at
the outer edge: phi_0 = 0, rho_0 = rho(U). Compatibility requires a single lambda = m/K > 0 with
rho(u) = rho_0 - lambda (phi(u) - phi_0) on the whole grid (zeros included; lambda fitted by least
squares; normalized residual = RMS(resid)/(max rho - min rho + 1e-12)). Verdict COMPATIBLE iff normalized
residual <= 1e-6 and lambda > 0; else INCOMPATIBLE, with the first structural kill located (widest maximal
stretch where rho = 0 while phi is strictly increasing, since Y >= 1 makes phi' = Y/u^2 > 0 everywhere).
Grid-convergence guard: the held test is rerun at 2x nodes; normalized residual must move by <= 1e-6.

Positive-control twin (must pass or the test is declared broken): carrier-only sphere (point baryon
dropped; machinery identical). Exact analytic solution of the coupled held system: psi(u) = rho0/(4 pi lam)
+ A sin(k u)/(k u), k = sqrt(4 pi lam), rho = rho0 - lam psi = -lam A sin(k u)/(k u) with A <= 0,
lambda = 1, rho0 = 1, A = -0.3, U = 0.8 (k U < pi so rho >= 0). The twin's residual must be <= 1e-9.

## Checks, thresholds and failure rules (each printed PASS/FAIL with measured value and threshold separately)

- K1 deficit reproduction: for the six frozen records, |computed deficit - CLOSURE stored deficit| <= 1e-3
  (stored values quoted to 3 decimals: 22.891, 22.959, 22.819 canonical; 23.042, 23.091, 22.993 alt).
  FAIL if any exceeds. A failed control aborts the lane as FAIL (no downstream numbers are reported).
- K2 split identity: |T^2/(T+u^2) - 1 - stored carrier| <= 1e-12 at both nodes of all six records.
- K3 Supply.lean box hypotheses on the six stored records: original[0] >= 48; 0 <= original[1]-original[0]
  <= 6; x_ta >= 112; 114 <= A <= 121; 0 <= B <= 121 (certify.py `static` asserts). Recorded per record.
- K4 extension table: all 24 non-frozen cells evaluated (bin midpoint -> snapped LMG node); unrepaired
  deficits, y, R, and box-hypothesis truth values printed per cell per footing. Descriptive; FAIL only if a
  cell cannot be evaluated.
- K5 admissibility of the repair, all 30 cells: C(first node) <= 1e-12; every rho_i >= -1e-15 (dense scan,
  between knots included); nodal C matches reintegration from the rho_i to <= 1e-12; no central blow-up
  (first-ten-cells density rule above, descriptive). Any violation => candidate REJECTED with the exact
  cell index and value.
- K6 endpoint inequality of the repair, all 30 cells: margin = T(1+C_rep(x), x) - R(y, x) >= -1e-9 where y
  uses the UNREPAIRED inner node A (holding A fixed, per CLOSURE). Printed per cell with the saturation
  count (margin == 0 within 1e-12) and deltas dT(0.8x), dT(x), max_u dT(u) versus the fit (descriptive;
  target fidelity is NOT gated here — regrade is a named open step).
- K7 held test on every repair: verdict, normalized residual, lambda*, widest structural kill (stretch of
  zero density with phi strictly increasing, its width in u and residual contribution). INCOMPATIBLE on the
  representative cell (canonical c @ 10.75) or any structural kill => held branch STOPPED with those numbers
  (an expected possible outcome, not a lane failure; it yields the REJECTED word for dynamical admissibility).
- K8 MUTATE planted negative shell: inject one negative increment (-0.05 in carrier-mass units at one
  interior cell between knots) into a copy of the canonical-c repair; the K5 rejection scan MUST fire and
  name the exact cell index and value. If the scan does not fire, the criteria were wrong -> say so in
  DEPARTURES.md and the lane FAILS.
- K9 MUTATE planted amplitude (deficit test bite): (a) common amplitude m added to BOTH stored nodes,
  m in {X/20, X/10, X/4, X} (Supply.lean integer-twentieths convention), all six records: deficit must stay
  strictly > 0 for every planting (numerical bite of all_inner_amplitudes); (b) outer-only amplitude
  (mass added at the outer node only, equivalent to raising C(x)): deficit must cross zero at a cure
  amplitude found by bisection in [0, 2X] with final deficit <= 1e-9 (sign sensitivity; the test is not
  vacuously always-FAIL). (a) failing => lane FAILS; (b) failing => criteria wrong -> DEPARTURES.md.

Word rule (frozen): conclude **CANDIDATE BUILT** iff K1-K6, K8, K9 pass AND K7 is COMPATIBLE on the
representative cell; otherwise conclude **REJECTED**, quoting the exact shell/bin and the number that killed
it (first failing check in order K1..K9, with measured value and threshold). A kinematically admissible
repair that fails K7 is delivered in full (profile, every number) as the artifact of the stopped held
branch, and the word is REJECTED for dynamical admissibility. No fabricated numbers; honest FAILs are
deliverables. Every printed number carries its source file and hypothesis set. No network. Repo-relative
paths only inside committed outputs. Scratch stays in _scratch/ and is not committed.

## Words used by this lane (exactly)

PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE —
for claims about the record. Lane-level words: CANDIDATE BUILT / REJECTED as defined above, and per-check
PASS/FAIL. The lane ends with the line: QW4_CARRIER_BUILD COMPLETE: N/M checks PASS.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.