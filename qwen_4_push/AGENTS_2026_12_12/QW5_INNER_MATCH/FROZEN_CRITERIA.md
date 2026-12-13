# QW5_INNER_MATCH · FROZEN CRITERIA (committed alone, before any script, number, result JSON or build output exists in this folder)

Carl's decision context (2026-12-12). WAVE5_STATUS.md names the top open physics item: **inner matching below
`0.12 x_ta` for the QW5_CARRIER_NONHELD annulus carrier** (that lane's REPORT §9.1, DEPARTURES D2/D11). The
annulus member stands on `[0.12 x_ta, 3.5 x_ta]` with `C = 0` at both faces; `0.12 x_ta` is a truncation at
the record's first lensing edge, not a dynamical boundary. The record's own origin cusp `Q = Mph(u) =
sqrt(1/4+u^2)-1/2` has `q2 = 1` exactly and admits no `C^2` regular carrier; every softened cusp
`0 < q2 < 1` forces `c4 < 0` and a NEGATIVE carrier density near the origin; `q2 > 1` needs `c2 != 0`
(the MOND-critical cusp). The only class left is `q2 <= 0`. This lane freezes the question: **does a central
charge profile with `q2 <= 0` exist whose regular carrier joins the annulus member at a matching radius
`u_m >= 0.12 x_ta` with `C`, `C'` continuous, and does the FULL member `0 -> 3.5 x_ta` pass every frozen
carrier test on each footing — or is a scoped no-go provable for a named inner family?**

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, reported separately everywhere. No
network. No fabricated numbers; an honest FAIL is a deliverable.

## Scope (frozen)

IN: (1) re-derive, symbolically and as literal zeros, the non-held local system, the carrier-first inversion,
the origin class for `q2 <= 0`, and the matching identities; (2) construct the central charge/carrier pair on
`[0, u_m]` and the FULL member on `[0, 3.5 x_ta]` per cell and per footing; (3) run the frozen tests on the
FULL member, in the frozen order, footings separate; (4) a class scan over target `q2 <= 0`; (5) a scoped
NO-GO for a named inner family if the construction cannot be completed; (6) twins/controls; (7) all numbers
from rerunnable scripts.

OUT (named, not attempted here): formation history or any time evolution; G0b moving-R3 flux balance;
spatial donor allocation; regrading the six fitted scores AS EVIDENCE (they stay controls; no gate word
moves); extended-source baryon profiles; non-spherical dynamics; the `f >= 99/100` certificate itself (its
premises are audited here as a diagnostic); any changing of the record's fitted charge above `0.12 x_ta`
(the construction below is frozen to leave every record shell-edge charge unchanged); the `mu` ladder below
the MKV1 benchmark; any claim about `q2 < 0` classes outside the named construction family.

## Read-only inputs (pins resolved in SOURCES.md at run time)

- qwen_4_push/AGENTS_2026_12_11/BRIEF.md, qwen_4_push/AGENTS_2026_12_12/WAVE5.md, WAVE5_STATUS.md.
- astra_63_push/THEORY.md (the non-held local system, the `F[C,Q]` split, the 99% certificate and its
  `z'(0)` premise); astra_63_push/CLOSURE.md section 1 (the carrier-first convention);
  astra_63_push/ONE_SHOT.md (the six compensated scores, the shell layout, "the debit starts at 1");
  astra_63_push/compensated_results.json, compensated.json; astra_63_push/certify.py `static`;
  astra_63_push/population.py, response.py, replay.py, shells.json, variants.json (projection machinery,
  run UNCHANGED into a scratch directory outside the repository);
  closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py + rgk1_layout.npz.
- qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/ in full (REPORT.md, FROZEN_CRITERIA.md, DEPARTURES.md,
  SOURCES.md, the four scripts, the captures, the two results JSONs): the annulus member, its stored
  numbers, its A2-A7 thresholds and its A6 protocol. Its A1/D1 origin lemma is re-derived here, not
  re-cited blindly.
- qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/FROZEN_CRITERIA.md: the two-radius test definition, the
  six W1 CENTRAL criteria and the record's own **carrier-first** convention ("build ONE enclosed-carrier
  profile chosen carrier-first (zero central mass, nonnegative density, nondecreasing enclosed mass on the
  entire radial grid), invert the split to the apparent profile"). That convention is what licenses the
  construction below: the carrier is chosen, the charge profile is its derived source.

## Units and definitions (frozen, the record's own)

Masses in M_b (point-baryon units), radii in r_M = sqrt(G M_b / a0), u = r/r_M, x_ta = r_ta/r_M.
T = apparent total enclosed mass in M_b units; Q = T - 1 = enclosed clock charge; C = enclosed carrier;
p = (Q-C)/u^2 = K P_r/a0; rho = C_u/(4 pi u^2) (dimensionless carrier density, QW4 K5); g = a0 T/u^2;
f = -a_c/g; eta = mu r_M (dimensionless stiffness); a_c/a0 = p/(1-|p|) - T/u^2.

**The non-held system (re-derived in this lane, sympy literal zeros).** From THEORY.md's three assumed local
equations and C_r = 4 pi r^2 rho/M, with T = 1 + Q:

    (N1)  p = (Q-C)/u^2,   |p| < 1
    (N2)  a_c/a0 = p/(1-|p|) - T/u^2
    (N3)  rho = C_u/(4 pi u^2)
    (N4)  C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|) = -eta^2 u^2 p/(1-|p|)
    (N5)  (C_u/(eta^2 u^2))_u = -W'(p) = -p/(1-|p|)  [the F[C,Q] Euler equation]

**The carrier-first inversion (frozen; derived from (N4) as a literal identity).** For any C^2 carrier,

    B  = (2 C_u/u - C_uu)/eta^2,
    p  = B/(u^2 + |B|),          |p| < 1 for every finite B,
    Q  = C + u^2 p.

For that Q, (N4) holds identically at every u; conversely every solution of (N4) has this form. This is the
inverse of the split, not a fit: the carrier is chosen, the charge profile is its source.

**Frozen member.** For each cell (variant c/m/p x footing canonical/alt) and each target `q2 <= 0`:

- `u_m = 0.20 x_ta`: the record's FIRST shell outer edge (`compensated.json` shell_edges[1]). Frozen, not
  fitted. The central charge/carrier pair lives on `[0, u_m]`; the annulus member lives on `[u_m, 3.5 x_ta]`.
- Central carrier: the MINIMAL-degree polynomial `C(u) = sum_{k=0..7} a_k (u/u_m)^k` in `s = u/u_m` (degree 7,
  8 coefficients, exactly determined by the 8 conditions below; no extra parameter, no fit).
  (a) `C(0) = C_u(0) = C_uu(0) = C_uuuu(0) = 0`  <=>  `c2 = c4 = 0` (four conditions; see the origin lemma).
  (b) `C(u_m) = C_ann(u_m)` and `C_u(u_m) = (C_ann)_u(u_m)` (two conditions: `C`, `C'` continuous).
      `C_ann` is the annulus member's own solution, re-solved in this lane.
  (c) `Q(u_m) = Q_rec(u_m)` (one condition: the derived central charge equals the record's fitted charge at
      the join, so `C''` is continuous there).
  (d) `Q(0.12 x_ta) = Q_rec(0.12 x_ta)` (one condition: the record's FIRST shell increment is unchanged, so
      the six W1 CENTRAL controls are not perturbed). Solved numerically as the one scalar root of a
      continuous function of `a_7` (see the root rule).
- Target class: `c4 = -eta^2 q2/(4(1-|q2|))` fixes `a_4 = c4 u_m^4`; the canonical member is `q2 = 0`
  (`c4 = 0`). The scan grid is `q2 in {0, -1e-3, -5e-3, -1e-2, -5e-2, -1e-1, -2e-1, -5e-1}`.
- Root rule (frozen): scan `a_7` over `[-1e7, 1e7]` on 20001 equally spaced points, bracket every sign
  change of `Q_in(0.12 x_ta; a_7) - Q_rec(0.12 x_ta)`, refine each bracket with Brent to 1e-15; if several
  roots exist take the one with the smallest `|a_7|`; if none exists the member is NOT CONSTRUCTIBLE for
  that target.
- FULL member: `C = C_in` on `[0, u_m]`, `C = C_ann` on `[u_m, 3.5 x_ta]`; `Q = Q_in` on `[0, u_m]`,
  `Q = Q_rec` on `[u_m, 3.5 x_ta]`. `Q` is continuous at `u_m`; `Q_u` may jump there (a charge-density jump
  at a record shell edge, the record's own convention). `C`, `C'` and `C''` are continuous at `u_m`.

## Checks, thresholds and failure rules (measured value and threshold printed separately; frozen order)

- **C0 derivation.** sympy reproduces (N1)->(N4), (N1)+(N2)+(N3)->(N5), the carrier-first inversion
  (`p = B/(u^2+|B|)`, `Q = C + u^2 p`, and `(N4)` as a literal zero under the inversion), the origin lemma
  below, and the matching identities. Any identity failing as a literal zero => STATEMENT FALSE for this
  reduction; the lane reports it and changes no threshold.
- **C1 annulus control (machinery).** The annulus member re-solved in this lane reproduces the stored
  QW5_CARRIER_NONHELD numbers: `C(0.8 x_ta)` and `C(x_ta)` to relative <= 1e-6, and `C(3.5 x_ta) = 0` to
  1e-9 max(1,Cmax). A control FAIL aborts the lane (no downstream number is reported).
- **C2 origin class.** On the inner pair: `|q2| <= 1e-6` (fitted from `Q_in` for `u <= 1e-2 u_m`),
  `|c2| <= 1e-9`, `|c4| <= 1e-9`, `|p(0+)| <= 1e-9`, and `rho(0+) >= 0` (the central carrier density,
  `= 3 c3/(4 pi)`). FAIL => that member is REJECTED.
- **C3 construction admissibility and matching.** On `[0, u_m]`: `C_u >= -1e-12` (nonnegative density),
  `|p| < 1` at every node, `Q_u >= -1e-12` (nonnegative charge density), `|C(u_m) - C_ann(u_m)| <= 1e-9
  max(1,Cmax)`, `|C_u(u_m) - (C_ann)_u(u_m)| <= 1e-8 (1+|(C_ann)_u(u_m)|)`, `|Q(u_m) - Q_rec(u_m)| <= 1e-9
  max(1,Q_rec(u_m))`, `|Q(0.12 x_ta) - Q_rec(0.12 x_ta)| <= 1e-7 max(1,Q_rec(0.12 x_ta))`. FAIL => member
  REJECTED.
- **C4 the two-radius nondecreasing-carrier test FIRST**, before any lens projection, on the FULL member:
  on `[0.8 x_ta, x_ta]`, `rho >= -1e-15 max|rho|` on a dense grid (between knots included) and
  `C(x_ta) >= C(0.8 x_ta)`; the measured ratio `C(0.8 x_ta)/C(x_ta)` is printed. The held window
  `[64/125, 1]` is printed as a DIAGNOSTIC ONLY (it is a consequence of the held monotonicity and is not a
  criterion of the non-held class). FAIL => member REJECTED.
- **C5 positivity on the full support.** `rho >= -1e-15 max|rho|` on `(0, x_ta]`, 20001 nodes on the inner
  piece and 40001 on the annulus piece, between knots included. Any violation => REJECTED with location and
  value.
- **C6 endpoints and admissible branch.** `C(0) = 0` (|C| <= 1e-12), `C(3.5 x_ta) = 0` (|C| <= 1e-9
  max(1,Cmax)), `|p| < 1` at every node; print `C(0.8 x_ta)`, `C(x_ta)`, `C_max` and its location.
- **C7 matched donors.** `|C(3.5 x_ta)| <= 1e-9 max(1,C_max)` and the first zero `x_z` of `C_u` after the
  maximum satisfies `x_z >= x_ta` (the debit `rho < 0` confined outside turnaround, the record's own
  "the debit starts at 1" convention).
- **C8 the six W1 CENTRAL controls, both footings separately.** Rebuild `responses.npz` by running the
  committed `astra_63_push/population.py` and `response.py` UNCHANGED into a scratch directory outside the
  repository. Machinery control: the rebuilt base chi2 equals `variants.json` base chi2 to relative
  <= 1e-6 on all six cells. Record control: the record's own compensated table by mass row reproduces the
  six ONE_SHOT.md numbers (70.591, 68.409, 72.352, 71.853, 72.916, 68.451) to <= 1e-3 and PASS. Member gate:
  the FULL member's per-body apparent-mass perturbation `delta T = delta Q` by mass row (the non-held
  forward law sets `T = 1 + Q`); a row PASSES iff `chi2_48` with `p >= 0.01` (`chi2 <= 73.68263852`) and all
  five group `|z| <= 2`, on that footing alone. Because C3 preserves `Q` at every record shell edge
  (`0.12 x_ta`, `0.20 x_ta`, and `Q = Q_rec` above `u_m`), the member's `delta Q` by mass row IS the
  record's compensated table and the six rows must reproduce it exactly; any deviation is reported. The
  member's own uniform-projection diagnostic (one row's increments applied to every body) is reported, NOT
  gated (the QW5_CARRIER_NONHELD D4 convention).
- **C9 held-equation audit on the full support.** `a_c/a0 = p/(1-|p|) - T/u^2`: report the fraction of nodes
  on `(0, x_ta]` with `|a_c|/a0 > 1e-6`, the median and the maximum on `[0.12 x_ta, x_ta]` (the origin
  divergence of `T/u^2` is reported as such, not as a gate). The member is NON-HELD iff the fraction is 1
  and max `|a_c|/a0` (on `[0.12 x_ta, x_ta]`) > 1e-6. A held member cannot be counted as a non-held carrier.
- **C10 certificate premises on the FULL member (diagnostic, not gated).** At the outer node report
  `q = Q(0.96 x_ta)`, `T(x_ta)`, `T-1-q`, `x_ta`, `b = eta x_ta`, `|p(x_ta)|`, `rho` on
  `[0.96 x_ta, x_ta]`, the truth value of every numeric premise (`q <= 120`, `T >= 119`, `T-1-q <= 1.04`,
  `x >= 112`, `b >= 200`, `|p| < 1`, `rho >= 0` on the final 4%, `C >= 0` at the inner face), the truth
  value of THEORY.md's `z'(0) >= z(0) > 0` premise (with `z = (q-C)/u`, `u = 1-s`), and the certificate
  algebra's `f = 1 - (T-1-C)/(T(1-|p|))` against the measured `f`. A FAIL of a numeric premise is a
  finding; the `z'(0)` premise is reported and, when `C(x_ta) >= q`, the record's "if `C(R) >= q` this is
  immediate" branch is reported as taken.
- **C11 twins/controls.** Each twin FAILS on content (the frozen check it attacks fires and rejects it);
  each control (the same procedure with the mutation undone) PASSES. A twin that passes means these
  criteria were wrong -> DEPARTURES.md and the twin is reported prominently.
- **C12 hygiene.** No absolute repo paths in committed files; every .md/.out/.py deliverable ends with the
  wave termination line; `_scratch/` is untracked and not committed.

## Words (frozen)

Per-check PASS/FAIL with measured value and threshold separate. Lane words, exactly: PROVED (scope) /
PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE, and the lane-level
**INNER MATCHING PROVED / NO-GO (scoped) / OPEN (exact step)**.

- **INNER MATCHING PROVED** is available only if the canonical member (`q2 = 0`) passes C1-C9 on all six
  cells, C2/C3 hold on every scanned target it claims, and C0/C11/C12 hold. Its scope is: "one FULL member
  `0 -> 3.5 x_ta` per cell, the record's own annulus member on `[0.20 x_ta, 3.5 x_ta]`, a central
  carrier-first degree-7 pair on `[0, 0.20 x_ta]` with `q2 = 0` (the boundary of the `q2 <= 0` class), the
  record's fitted charge preserved at every shell edge, matched donors, MKV1 stiffness, both footings
  separate; the central charge profile is a DATA INPUT the record does not supply, not a derived profile;
  the six W1 CENTRAL rows are controls only."
- **NO-GO (scoped)** requires an explicit exclusion of a NAMED inner family, every member, with numbers:
  here the named family is "the frozen degree-7 carrier-first construction at `u_m = 0.20 x_ta` with target
  `q2 < 0`". If every `q2 < 0` target on the scan grid fails C2/C3, the lane reports NO-GO (scoped) FOR
  THAT FAMILY and states plainly that no general no-go for all `q2 < 0` central profiles is claimed.
- **OPEN (exact step)** otherwise, naming the step (no root; a required input missing; a measure-zero
  parameter choice) - never a silent PASS.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
