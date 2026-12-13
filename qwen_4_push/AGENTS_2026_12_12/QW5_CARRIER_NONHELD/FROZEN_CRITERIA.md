# QW5_CARRIER_NONHELD · FROZEN CRITERIA (committed alone, before any script, number, Lean file or build output exists in this folder)

Carl's decision context (2026-12-12). WAVE5_STATUS.md names the one open door left by QW5_CARRIER_DYN's
held-family NO-GO: **the non-held a_c != 0 carrier via THEORY.md's F[C,Q] variational split** (WAVE4_CLOSE.md
item 2: "Require a dynamically produced profile with matched donors"). The held lane excluded the class
"static held solutions of its (E1)-(E6) with unit point baryon, |p| < 1, T(0) = 1, regular core, rho >= 0 on
(0, x_ta], matched donors" by the ratio window 64/125 <= C(x)/C(0.8x) <= 1 against the six stored ratios
(+0.221504, +0.220950, +0.222090, -0.178823, -0.178336, -0.179304). That argument used a_c = 0 at every step.
This lane freezes the non-held question: does the same system with a_c != 0 contain a carrier that carries the
record, with positivity, endpoint behaviour and matched donors, or is the non-held family excluded too?

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled:
canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, reported separately everywhere. No network. No
fabricated numbers; an honest FAIL is a deliverable.

## Scope (frozen)

IN: (1) re-derive, in this lane and symbolically, the record's non-held spherical system from THEORY.md's own
equations (p = (Q-C)/x^2 with |p| < 1; S_r = a_c + g = a0 p/(1-|p|); C_r = 4 pi r^2 rho/M;
C_rr - 2C_r/r = -mu^2 (Q-C)/(1-|p|)), its F[C,Q] variational split, the Euler equation and the second
variation; (2) the exact origin series of the non-held family and every regular class; (3) the named
sub-families below; (4) the frozen tests in the frozen order, per cell and per footing; (5) a scoped NO-GO if
the family is excluded; (6) the Lean algebraic layer; (7) twins/controls.

OUT (named, not attempted here): formation history or any time evolution; G0b moving-R3 flux balance; spatial
donor allocation and overlap budgets; regrading the six fitted scores AS EVIDENCE (they stay controls; no gate
word moves); extended-source baryon profiles (no committed profile exists at these nodes); non-spherical
dynamics; the f >= 99/100 certificate itself (its premises are audited here as a diagnostic only).

## Read-only inputs (pins resolved in SOURCES.md at run time)

- qwen_4_push/AGENTS_2026_12_11/BRIEF.md, qwen_4_push/AGENTS_2026_12_12/WAVE5.md, WAVE5_STATUS.md,
  CODEX_HINTS_2026_12_12.md.
- astra_63_push/THEORY.md (the non-held local system, the F[C,Q] split, the held limit
  C = T^2/(T+x^2) - 1, the 99% certificate; read-only); astra_63_push/CLOSURE.md section 1 and section 2;
  astra_63_push/WAVE4_CLOSE.md item 2; astra_63_push/ONE_SHOT.md (the six-case fit, shell layout, debit
  convention); astra_63_push/certify.py `static`; compensated.json; compensated_results.json;
  astra_63_push/population.py, response.py, forward.py, replay.py (projection machinery, run unchanged into a
  scratch directory outside the repository); astra_63_push/shells.json; astra_63_push/variants.json.
- qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN/ in full (REPORT.md, FROZEN_CRITERIA.md, DEPARTURES.md,
  scripts); qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/ in full (the amplitude obstruction and the
  compensated shell table); closure_2026_12_10/FDP1_field_depletion_cost/A2/RESULT.md (held affine relation,
  flat_zone_negative); closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py +
  rgk1_layout.npz (node machinery, reused exactly as certify.py `static` uses it).

## Units and definitions (frozen, the record's own)

Masses in M_b (point-baryon units), radii in r_M = sqrt(G M_b / a0), u = r/r_M, x_ta = r_ta/r_M.
T = apparent total enclosed mass in M_b units; Q = T - 1 = enclosed clock charge; C = enclosed carrier;
p = (Q-C)/u^2 = K P_r/a0 = the polarization slot; rho = C_u/(4 pi u^2) = dimensionless carrier density
(the record's convention, QW4 K5); g = a0 T/u^2; f = -a_c/g (inward acceleration fraction);
eta = mu r_M (dimensionless stiffness).

**The non-held system (to be DERIVED in this lane, sympy literal zeros).** From THEORY.md's three assumed
local equations and C_r = 4 pi r^2 rho/M, with T = 1 + Q:

    (N1)  p = (Q-C)/u^2,   |p| < 1
    (N2)  a_c/a0 = p/(1-|p|) - T/u^2                [S_r = a_c + g = a0 p/(1-|p|)]
    (N3)  rho = C_u/(4 pi u^2)
    (N4)  C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)     [N1+N2+N3 differentiated; a_c never set to zero]
    (N5)  (C_u/(eta^2 u^2))_u = -W'(p) = -p/(1-|p|)  [the F[C,Q] Euler equation]

The HELD lock is the special case a_c = 0, i.e. p/(1-|p|) = T/u^2 identically. (N4) with that lock and the
algebraic split is QW5_CARRIER_DYN's (E1)-(E6); the held lane's inequality (E6) is NOT assumed here.

**F[C,Q] (THEORY.md's split, frozen).** With W(p) = -|p| - log(1-|p|), W'(p) = p/(1-|p|),
W''(p) = 1/(1-|p|)^2 > 0,

    F[C,Q] = int [ (C_u)^2/(2 eta^2 u^2) + u^2 W((Q-C)/u^2) ] du.

Its Euler equation is (N5) = (N4). The second variation in a carrier perturbation k (fixed Q, fixed endpoints)
is int [ (k_u)^2/eta^2 + W''(p) k^2 ] du/u^2, strictly positive for nonzero k, so at most one smooth interior
stationary split exists for given Q and boundary values. Positivity is checked AFTER solving, never imposed.

## The family (frozen; NO parameter is introduced or fitted)

Frozen node: log10 M_b = 10.75, z = 0.3 (the six stored `static` records), per cell = variant c/m/p x footing
canonical/alt; r_M, x_ta, X from the committed RGK1 node machinery, exactly as certify.py `static` reads them.

**The charge (frozen input, the record's own fit, THEORY.md's "interpret the fitted enclosed cold profile as
the actual source").** On the record's radii

    Q(u) = M3(u) + added(u) - debit(u),

where M3(u) is the committed adopted-layout cold enclosed mass at radius u (rgk1_layout_eval.M3), `added` is
the record's compensated table for the 10.75 mass bin (compensated.json `tenths_of_XMb` row [2,2,2,0,4], i.e.
w = 0.2, 0.2, 0.2, 0.0, 0.4 of X, uniform in volume between the committed shell edges 0.12, 0.20, 0.30, 0.42,
0.60, 0.80 x_ta) and `debit` is exactly sum(w) X uniform in volume between 1.00 x_ta and 3.50 x_ta (the
record's donor edges). This reproduces the stored pair exactly: 1 + Q(0.8 x_ta) = A, 1 + Q(x_ta) = B.

Two named sub-families:

- **(F-origin) origin-regular.** Solutions of (N1)-(N4) with Q as above, C(0) = C_u(0) = 0, C of class C^2 on
  (0, x_ta], |p| < 1, eta = mu r_M at the record's conditional benchmark mu = 198/Mpc (MKV1). This is the
  physically complete object: a carrier regular at the centre.
- **(F-annulus) record annulus.** The unique stationary point of F[C,Q] on the record's own lensing annulus
  [u1, u2] = [0.12 x_ta, 3.50 x_ta] with the matching boundary values C(u1) = C(u2) = 0 and |p| < 1 (the
  record's grid edges: mass below 0.12 x_ta is folded into the first shell by the committed projection). This
  is THEORY.md's own "finite annulus with matching boundary values" problem.

## Checks, thresholds and failure rules (measured value and threshold printed separately)

- **A0 derivation.** sympy reproduces (N1)->(N4), (N1)+(N2)+(N3)->(N5) as literal zeros, the forward law
  Q = T - 1 = C + u^2 p, and the held equivalence a_c = 0 <=> p/(1-|p|) = T/u^2. Any identity failing as a
  literal zero => STATEMENT FALSE for this reduction; the lane reports that and changes no threshold.
- **A1 origin lemma (F-origin).** With Q = u^2 - u^4 + 2u^6 - ... (the record's cusp; q2 = 1 exactly) and
  |p| < 1: |p| < 1 forces C = c2 u^2 + c4 u^4 + O(u^6) with 2 c2^2 + eta^2 c2 = eta^2 (0 < c2 < 1) and
  c4 = eta^2/(4 c2^2 - eta^2); for eta > 1, c4 < 0 and rho = C_u/(4 pi u^2) < 0 for every
  u > u* = sqrt(c2/(2|c4|)). Any class with C = o(u^2) has p -> 1 at the origin and is excluded by |p| < 1.
  FAIL of positivity on (0, x_ta] for every member => the family is EMPTY (proof, not a measurement).
- **A2 two-radius nondecreasing-carrier test FIRST**, applied before any lens projection, to every
  constructible member: on [0.8 x_ta, x_ta], rho >= 0 on a dense grid including between knots, and
  C(x_ta) >= C(0.8 x_ta); the measured ratio C(0.8 x_ta)/C(x_ta) is printed. The held window
  [64/125, 1] is printed as a DIAGNOSTIC ONLY: it is a consequence of the held (E6) monotonicity and is not
  a criterion of the non-held class. FAIL of the nondecreasing requirement => that member is REJECTED.
- **A3 positivity.** rho >= -1e-15 * max|rho| on a 20001-node dense grid on (0, x_ta] for F-origin and
  (u1, x_ta] for F-annulus, between knots included. Any violation => that cell is REJECTED with its exact
  location and value.
- **A4 endpoint behaviour.** C(0) = 0 (F-origin) / C(u1) = 0 (F-annulus); C(3.5 x_ta) = 0 for F-annulus;
  |p| < 1 at every node; print C(0.8 x_ta), C(x_ta), C_max and its location.
- **A5 matched donors.** |C(3.5 x_ta)| <= 1e-9 * max(1, C_max) and the debit confined outside turnaround: the
  first zero x_z of C_u after the maximum satisfies x_z >= x_ta (rho < 0 only on (x_z, 3.5 x_ta]).
- **A6 the six W1 CENTRAL controls, both footings separately.** Rebuild responses.npz by running the committed
  astra_63_push/population.py and response.py UNCHANGED into a scratch directory outside the repository.
  Machinery control: the rebuilt base chi2 must equal variants.json `base` chi2 to relative <= 1e-6 on all six
  cells. Record control: the record's own compensated table by mass row must reproduce the six ONE_SHOT.md
  numbers (70.591, 68.409, 72.352, 71.853, 72.916, 68.451) to <= 1e-3 and PASS. Gate: the member's own
  per-body apparent-mass perturbation (delta T = delta Q by mass row, which is the member's prediction
  because the non-held forward law sets T = 1 + Q) scored through the committed machinery; a row PASSES iff
  chi2_48 with p >= 0.01 (chi2 <= 73.68263852) and all five group |z| <= 2, on that footing alone.
  Diagnostic (not a gate, reported): the frozen-node uniform projection of the QW5_CARRIER_DYN D5 convention
  (one mass row's increments applied to every body), with its numbers.
- **A7 held-equation audit.** (i) a_c/a0 = p/(1-|p|) - T/u^2 on the member: report min/max/median |a_c|/a0 and
  the fraction of the interval with |a_c|/a0 > 1e-6. The member is NON-HELD iff that fraction is 1 and
  max |a_c|/a0 > 1e-6; a member with a_c = 0 is a held state, and QW5_CARRIER_DYN's no-go applies to it -
  such a member cannot be counted as a non-held carrier. (ii) the held-lock residual and the (E1)-(E6)
  residuals at the nodes. (iii) diagnostic: f = -a_c/g at 0.8 x_ta, x_ta, 3.5 x_ta against THEORY.md's
  f >= 99/100 certificate premise, and the certificate's z'(0) >= z(0) > 0 premise - reported, NOT gated.
- **A8 Lean.** The algebraic layer only: the F[C,Q] Euler identity in cleared form, the second-variation
  positivity, the forward law Q = C + u^2 p, the held equivalence, the origin balance 2c^2 + eta^2 c = eta^2
  with 0 < c < 1, the sign of c4 for eta > 1, and the density turn. Axioms exactly
  [propext, Classical.choice, Quot.sound] or fewer; non-standard 0; zero sorry/admit; #print axioms over every
  theorem; build from source into an empty folder OUTSIDE the repository with the record lake build folder off
  LEAN_PATH; driver peak resident memory reported; the run ends with QW5_CARRIER_NONHELD BUILD OK only if
  everything holds.
- **A9 twins/controls.** Each twin FAILS on content; each control (the twin with its mutation undone) COMPILES;
  captured .out for both. A twin that passes means these criteria were wrong -> DEPARTURES.md.
- **A10 hygiene.** No absolute repo paths in committed files; every .md/.out/.lean deliverable ends with the
  wave termination line; _scratch/ is untracked and not committed.

## Words (frozen)

Per-check PASS/FAIL with measured value and threshold separate. Lane words, exactly: PROVED (scope) /
PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE, and the lane-level
NON-HELD CARRIER PROVED / NO-GO (scoped) / OPEN (exact step).

- **NON-HELD CARRIER PROVED** is available only for a family with a member that passes A2-A6 on all six cells
  and is confirmed non-held by A7, with A0/A8/A9 holding. Its scope would be "one non-held (a_c != 0) carrier
  per cell on the record's own lensing annulus, the record's fitted charge as source, matched donors, MKV1
  stiffness, the six W1 CENTRAL rows as controls only; the origin is not modelled".
- **NO-GO (scoped)** requires an explicit inequality excluding a NAMED family, every member, with no reliance
  on the held lane's ratio window. If A1 proves rho < 0 beyond u* for every member of (F-origin), the family as
  named there is empty and the lane word is NO-GO (scoped) to it; a surviving (F-annulus) member is then
  reported as PROVED MODULO <the inner matching below 0.12 x_ta>, never as NON-HELD CARRIER PROVED.
- **OPEN (exact step)** otherwise, naming the step (score machinery unavailable; a required input missing; a
  measure-zero parameter choice) - never a silent PASS.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
