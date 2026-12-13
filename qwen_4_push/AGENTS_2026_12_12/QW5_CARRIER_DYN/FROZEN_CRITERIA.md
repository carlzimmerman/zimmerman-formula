# QW5_CARRIER_DYN · FROZEN CRITERIA (committed alone, before any script, number, Lean file or build output exists in this folder)

Carl's decision context (2026-12-12). WAVE5.md dispatches this lane on WAVE4_CLOSE.md item 2: G11a/G13a
"preserve the six fitted scores as controls. Require a dynamically produced profile with matched donors."
QW4_CARRIER_BUILD (REPORT.md, commit 8c5ade882d) passed positivity and endpoint tests in 30/30 cells and failed
the held equation in all 30 (K7, first killer), because its carrier was INSERTED (a running-maximum repair of the
fitted profile) and not a solution. Polarization supplies no independent free multiplier
(astra_63_push/polarization/RESULT.md). The remaining question this lane freezes: does the held class of the
static action contain a carrier that is DERIVED as a solution, with positivity, endpoint behaviour and matched
donors, and that also passes the six W1 CENTRAL controls on both footings separately?

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled:
canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, reported separately everywhere. No network. No
fabricated numbers; an honest FAIL is a deliverable.

## Scope (frozen)

IN: (1) re-derive, in this lane and symbolically, the held system of the static spherical reduction from the
action's own equations (DJN1's EL_rho and EL_Phi with N = rho + div P, spherical, uniform mu, held branch
a_c = 0) - the carrier is to be a SOLUTION of that system, never inserted; (2) construct and solve its exact
family (the free amplitude and the stiffness), with the origin behaviour proved; (3) apply the two-radius
nondecreasing-carrier test FIRST, before any lens projection; (4) positivity of the carrier density on
(0, x_ta] and matched donors (net carrier mass zero at the record's donor outer edge 3.5 x_ta, debit confined
outside turnaround); (5) instantiate the family member fixed by the theory's own stiffness benchmark and the
matched-donor condition - NO parameter is tuned to any score or record - and run the six W1 CENTRAL controls
(c,m,p x canonical,alt at log10 M_b = 10.75, z = 0.3) on each footing separately, with the debit and (as a
diagnostic) without it; (6) the Lean algebraic layer of the chain; (7) a scoped NO-GO if the family is excluded.

OUT (named, not attempted here): regrading the six fitted scores AS EVIDENCE (they stay controls; any score of a
new profile is a mechanism test, not evidence, and no gate word moves); G0b moving-R3 flux balance; spatial donor
allocation and overlap budgets across hosts; non-spherical or non-static (a_c != 0) dynamics; extended-source
baryon profiles (no committed profile exists at these nodes); any change to the six fitted scores or to any gate.

## Read-only inputs (pins resolved in SOURCES.md at run time)

- qwen_4_push/AGENTS_2026_12_11/BRIEF.md (393f0a9049), qwen_4_push/AGENTS_2026_12_12/WAVE5.md (6dfecff195),
  qwen_4_push/AGENTS_2026_12_12/CODEX_HINTS_2026_12_12.md (4517c75aa0).
- astra_63_push/CLOSURE.md (6d19b7f2a9) section 1 steps 1-2 and section 2; WAVE4_CLOSE.md (a1c1173e52) item 2;
  ONE_SHOT.md (74fbabafbb) - the six-case fit, the shell layout and the debit convention, the obstruction in
  words; THEORY.md (fbb4b0d5be) - the record's own statement of the assumed local equations and the held limit
  C = T^2/(T+x^2) - 1; Supply.lean (74fbabafbb) - Astra63.all_inner_amplitudes (cited, not re-proved);
  polarization/RESULT.md (1046e82969) - no independent free multiplier; certify.py (74fbabafbb) `static` - the
  six stored records and the point-baryon split; compensated.json / compensated_results.json (74fbabafbb);
  response.py / replay.py / forward.py / population.py (74fbabafbb) - the projection machinery, run unchanged
  into a scratch directory.
- closure_2026_12_10/DJN1_dynamic_join/RESULT.md (6bfbfef20a) + DJN1.lean - EL_rho, EL_Phi, N = rho + div P;
  closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md (1897c6f44e) - the static reduction and the
  P elimination; closure_2026_12_10/FDP1_field_depletion_cost/A2/RESULT.md (35a2a6c817) - the held affine
  relation and flat_zone_negative; QW4_CARRIER_BUILD/ (fc09dd2e05, 8c5ade882d, 89f8dce588) in full - the
  inserted-profile artifact, its K7 numbers and its structural note.
- closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py + rgk1_layout.npz (2b49fa87e9) -
  node machinery, reused exactly as certify.py `static` uses it.

## Units and definitions (frozen, the record's own)

Masses in M_b (point-baryon units), radii in r_M = sqrt(G M_b / a0), u = r/r_M, x = r_ta/r_M.
T = apparent total enclosed mass in M_b units; Q = T - 1 = enclosed clock charge; C = enclosed carrier;
rho_M = C_u / (4 pi u^2) = dimensionless carrier density (the record's cell-density convention, QW4 K5);
p = (Q - C)/u^2 = K P_r / a0 = the polarization slot; eta = mu r_M (dimensionless stiffness).
Point-baryon split, as frozen by CLOSURE/certify.py: Y = T^2/(T+u^2) = enclosed source = 1 + C;
forward law T(Y,u) = (Y + sqrt(Y^2 + 4 Y u^2))/2.

## The held system to be DERIVED (W1's target statement, not an input)

From DJN1's action equations on the spherical reduction (EL_rho: rho = -(mu^2/K) S; EL_Phi:
(1/r^2)(r^2 Phi_r)_r = 4 pi G (rho_b + N); N = rho + div P, no central polarization flux; held branch a_c = 0 so
S_r = g = G M T/r^2; p = K P_r/a0; C_r = 4 pi r^2 rho/M):

    (E1)  p/(1-|p|) = T/u^2                      [held lock: S_r = a0 p/(1-|p|) = a0 T/u^2]
    (E2)  C = Q - p u^2 = T^2/(T+u^2) - 1        [exact algebraic consequence of (E1)]
    (E3)  C_u = 4 pi u^2 rho_M                   [definition of the enclosed carrier]
    (E4)  rho_r = -(mu^2/K) S_r                  [EL_rho with the lock]
    (E5)  C_uu - 2 C_u/u = -eta^2 T              [E3 + E4 + E1, differentiated; eta = mu r_M]
    (E6)  (C_u/u^2)_u = -eta^2 T/u^2 < 0         [first integral of (E5) with (E3)]

w := C_u/u^2 = 4 pi rho_M is therefore STRICTLY DECREASING in u wherever T > 0, for every mu > 0. (E2) and (E5)
are two relations for T (equivalently C); the solution family carries ONE free amplitude plus eta.

Origin behaviour (to be proved in W1): with T(0) = 1, C(0) = C_u(0) = 0 (regular core, no central carrier point
mass) the solution satisfies C(u) = (eta^2/2) u^2 + a3 u^3 + O(u^4), a3 the single free amplitude; hence
rho_M = eta^2/(4 pi u) + O(1): the held carrier is a 1/u cusp, positively divergent at the centre, for every
mu > 0. (No statement of this lane uses anything but (E1)-(E6).)

Ratio theorem (to be proved in W1/W2 and in Lean at the two-shell level): if rho_M >= 0 on [u1,u2] then
C(u2) >= C(u1) (the two-radius nondecreasing-carrier test); and with w strictly decreasing, C(u)/u^3 is
nonincreasing, so for 0 < s < 1 and rho_M >= 0 on [0,Y]:

    0.8^3 = 0.512 <= C(0.8 Y)/C(Y) <= 1        (general s: s^3 <= ratio <= 1; sharp two-shell form
                                                 C(Y) <= (1/s^3) C(sY) = (125/64) C(0.8Y) at s = 4/5).

## Family, instantiation rule (frozen; NO fitting to any score or stored record)

Family members: solutions of (E1)-(E6) with T(0)=1, C(0)=C_u(0)=0, free (eta, a3) with eta > 0.
- eta from the record's conditional constant-stiffness benchmark: mu = 198/Mpc (MKV1; THEORY.md), i.e.
  eta = mu r_M per cell and footing (r_M = sqrt(G M_b/a0) with the cell's a0).
- a3 fixed by MATCHED DONORS: shoot for the unique a3 such that C(3.5 x_ta) = 0, with the zero crossing
  x_z = inf{u : w(u) = 0} >= x_ta, so the debit rho_M < 0 is confined to (x_z, 3.5 x_ta] - outside turnaround,
  the record's own convention ("the debit starts at 1", certify.py `static`). Net carrier mass zero.
- Descriptive only (post hoc, never evidence): the mu ladder 198, 19.8, 1.98, 0.198, 0.0198, 0.00198 /Mpc under
  the same matched-donor rule, reported with the same numbers and labelled descriptive.

## Checks, thresholds and failure rules (each printed PASS/FAIL with measured value and threshold separately)

- W1 derivation: sympy reproduces (E1) -> (E2) and (E3),(E4),(E1) -> (E5) -> (E6) as literal zeros; the
  solution family satisfies (E5) and (E6) to <= 1e-12 normalized; the origin series (E7) coefficient
  eta^2/2 verified against the ODE at u = 1e-8..1e-4. Any identity failing as a literal zero => the held system
  is STATEMENT FALSE for this reduction and the lane reports that, changing no threshold.
- W2 machinery controls: (a) exact solution at eta = 0: C = a u^3 solves (E5) with literal residual 0 and the
  solver must reproduce it to <= 1e-12; (b) grid convergence: doubling the node count must cut the (E5) residual
  by >= 3.5x (expected 4, second order); (c) algebraic self-consistency T <-> C at every node <= 1e-12.
  Any of (a),(b),(c) failing => the solver is declared broken and no derived number is reported.
- W3 family existence, per cell (six cells): shooting converges; uniqueness (|dC(3.5x)/da3| > 0, bracketed);
  positivity: rho_M >= -1e-15 on a 4001-node dense grid on (0, x_ta] (between knots included); two-radius test
  C(x_ta) >= C(0.8 x_ta) PASSES; measured ratio C(0.8x)/C(x) inside [0.512, 1] as the theorem requires;
  matched donors: |C(3.5 x_ta)| <= 1e-12 and x_z >= x_ta. Any violation => that cell is REJECTED with its exact
  index and value.
- W4 record comparison (descriptive, not a gate): the stored pair (A,B) at 0.8x and x implies the record ratio
  C(x)/C(0.8x) = (B^2/(B+x^2)-1)/(A^2/(A+0.64x^2)-1), printed per cell; a held member can reproduce the pair only
  if that ratio is in [0.512, 1]. Also, for a member matching the stored inner node A at 0.8x, the forced outer
  value T(x) >= R(y,x) is computed together with its excess over the stored B. Numbers only; no threshold.
- W5 six W1 CENTRAL controls on both footings (the gate of this lane): rebuild responses.npz by running the
  committed astra_63_push/population.py and response.py UNCHANGED into a scratch directory outside the repo;
  machinery control: the committed base and the committed shells.json table at m = 0.9 and 1.0 must reproduce
  the committed chi2 (199.11175882823207 / 195.82665415200586 base; 72.04168250495454 / 70.169 at 0.9;
  71.69247695475796 / 69.981 at 1.0) to relative <= 1e-6 and all five group z to <= 1e-6. If the control fails,
  W5 is NOT EVALUATED and the word is OPEN with that exact step. Scoring rule: a row PASSES iff chi2_48 with
  p >= 0.01 (chi2 <= 73.68263852) and all five group |z| <= 2, on that footing alone. The derived profile is
  scored by its 11-shell increments C(u_{k+1})-C(u_k) on the committed edges 0.12..4 x_ta, the mass below
  0.12 x_ta folded into the first shell (frozen approximation; that mass is <= 5% of C(0.8x) for every member
  and is printed), with the matched debit included, and separately without the debit (diagnostic).
- W6 word rule (frozen):
  DYNAMIC CARRIER PROVED requires W1, W2, W3 PASS on all six cells AND W5 PASS on both footings with the
  matched debit. A DYNAMIC CARRIER PROVED word is scoped to "one derived held profile, mu at the MKV1
  benchmark, matched donors, six W1 CENTRAL controls as controls only".
  NO-GO (scoped) requires an explicit inequality excluding a NAMED family, every member, and no reliance on
  the known amplitude obstruction (Astra63.all_inner_amplitudes is cited as a control, never as the argument).
  The named family this lane is prepared to exclude is: static held solutions of (E1)-(E6) with a unit point
  baryon, |p| < 1, T(0) = 1, regular core, rho_M >= 0 on (0, x_ta], matched donors, that reproduce the six
  stored endpoint pairs (A,B) within 1e-3 relative. Every such member is excluded by the ratio window
  [0.512, 1] against the stored ratio, an explicit inequality that holds for every mu and every amplitude.
  If W5 fails for the benchmark member and for every member of the frozen mu ladder, that is reported as a
  measured (numerical, not proved) exclusion of the record-compatible subclass only.
  OPEN (exact step) otherwise, naming the step (score machinery unavailable; a required input missing; or a
  measure-zero parameter choice) - never a silent PASS.
- W7 Lean: the algebraic layer only - (E2) as an exact equivalence, 0 < p < 1, the two-shell ratio window
  s^3 <= C(sY)/C(Y) <= 1 with the sharp 125/64 form at s = 4/5, the leading coefficient a = eta^2/2, and the
  record ratios lying outside the window. Axioms exactly [propext, Classical.choice, Quot.sound] or fewer;
  non-standard 0; zero sorry/admit; #print axioms over every theorem; build from source into an empty folder
  OUTSIDE the repository with the record lake folder off LEAN_PATH (Lean 4.34.0-rc2, Mathlib 85e3a25e006c);
  peak resident memory reported.
- W8 twins/controls: each twin FAILS on content, each control compiles/passes (recorded in twins/ and
  twins/controls/ with captured .out). A twin that passes means these criteria were wrong -> DEPARTURES.md.
- W9 hygiene: no absolute paths in committed files; every file ends with the wave termination line; scratch in
  _scratch/ (untracked, not committed).

## Words used by this lane (exactly)

PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE for claims
about the record; lane-level words DYNAMIC CARRIER PROVED / NO-GO (scoped) / OPEN (exact step); per-check
PASS/FAIL with measured value and threshold separate. The lane never writes a gate word, never adopts anything.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
