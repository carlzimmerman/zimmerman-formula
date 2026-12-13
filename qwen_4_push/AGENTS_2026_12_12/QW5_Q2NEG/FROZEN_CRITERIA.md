# QW5_Q2NEG · FROZEN CRITERIA

(committed alone, before any script, number, result JSON or capture exists in this folder)

Lane QW5_Q2NEG, qwen_4_push wave 2026-12-12. Branch main. Carl's decision context: WAVE5_STATUS.md
names as an open item "the `q2 < 0` inner family beyond degree-7". QW5_INNER_MATCH (`0ee9ada7cc`)
established a FULL member `0 -> 3.5 x_ta` whose central charge/carrier pair sits on the BOUNDARY of the
`q2 <= 0` class (`q2 = 0` exactly), and its own frozen scan found that at `u_m = 0.20 x_ta` in the
degree-7 carrier-first family the only admissible target is `q2 = 0`: `q2 = -1e-3` passes carrier
positivity and fails ONLY the frozen charge-density-sign clause; `q2 <= -5e-3` fail carrier positivity
at the origin (`c3 < 0`). That lane named the open step: "the `q2 < 0` inner family beyond the frozen
degree-7 construction ... a family with an explicitly negative-density core ... Whether such a member
can also preserve the record's shell totals is the exact next step" (QW5_INNER_MATCH REPORT §10.1, and
DEPARTURES D4: no general no-go for all `q2 < 0` was claimed).

**The frozen question.** Does a `q2 < 0` inner charge/carrier pair exist — beyond the degree-7 family —
that joins the record's own annulus member with `C`, `C'`, `C''` continuous and REPRODUCES the record's
shell charges exactly, and that passes the frozen carrier battery on BOTH footings? Or is a scoped no-go
provable for a named inner family, every member excluded by an explicit inequality?

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`, reported separately everywhere.
No network. No fabricated numbers; an honest FAIL is a deliverable. Frozen outcomes: **Q2<0 MEMBER**
(witness + all tests, both footings) / **NO-GO (scoped)** / **OPEN**.

## 1 · Scope

IN: (1) re-derive, symbolically and as literal zeros, the non-held local system, the carrier-first
inversion, the origin class for `q2 < 0`, the central-density/polarization identity and the matching
identities; (2) construct inner pairs with `q2 < 0` in the named families of §3 and join them to the
record's annulus member at `u_m = 0.20 x_ta`; (3) run the frozen battery of §5 on every member, both
footings separate; (4) per-family thresholds by frozen bisection; (5) any scoped no-go that the exact
identities give, stated as an explicit inequality per member; (6) twins/controls; (7) all numbers from
rerunnable scripts.

OUT (named, not attempted here): formation history or any time evolution; any moving solution; G0b
moving-R3 flux balance; regrading the six fitted W1 scores AS EVIDENCE (they stay controls; no gate word
moves); extended-source baryon profiles; non-spherical dynamics; the `f >= 99/100` certificate itself
(its premises are reported as a diagnostic only); the `mu` ladder below the MKV1 benchmark; the record's
charge above `0.20 x_ta` (the construction below leaves every record shell-edge charge unchanged); any
claim about `q2 < 0` families not named in §3.

## 2 · Read-only inputs (pins resolved in SOURCES.md at run time)

- `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`, `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md`.
- `astra_63_push/THEORY.md` (the non-held local system, the `F[C,Q]` split, the 99% certificate and its
  `z'(0)` premise); `astra_63_push/CLOSURE.md` §1 (the carrier-first convention); `astra_63_push/ONE_SHOT.md`
  (the six compensated scores, the shell layout, "the debit starts at 1"); `astra_63_push/compensated_results.json`,
  `astra_63_push/compensated.json`; `astra_63_push/certify.py` `static`; `astra_63_push/population.py`,
  `response.py`, `replay.py`, `shells.json`, `variants.json` (the projection machinery, run UNCHANGED into a
  scratch directory outside the repository); `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/`
  `rgk1_layout_eval.py` + `rgk1_layout.npz`.
- `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/` in full: the annulus member, its stored numbers and
  its A2-A7 thresholds and A6 protocol.
- `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/` in full: its FROZEN_CRITERIA.md, REPORT.md, DEPARTURES.md,
  the four scripts and the two results JSONs. Its degree-7 construction, its root rule and its C2/C3/C4/C5/C6/C7/C9
  thresholds are reproduced here as the **F0 control**, not re-cited blindly.
- `qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/FROZEN_CRITERIA.md`: the carrier-first convention ("zero
  central mass, nonnegative density, nondecreasing enclosed mass on the entire radial grid") and the two-radius
  test definition.

## 3 · Units, definitions, and the named inner families

Masses in `M_b` (point-baryon units), radii in `r_M = sqrt(G M_b / a0)`, `u = r/r_M`, `x_ta = r_ta/r_M`.
`T = apparent total enclosed mass in M_b`; `Q = T - 1 = enclosed clock charge`; `C = enclosed carrier`;
`p = (Q-C)/u^2 = K P_r/a0`; `rho = C_u/(4 pi u^2)` (dimensionless carrier density, QW4 K5);
`psi = C_u/u^2 = 4 pi rho`; `g = a0 T/u^2`; `f = -a_c/g`; `eta = mu r_M` (dimensionless stiffness).

**The non-held system** (re-derived here, sympy literal zeros, from THEORY.md's three local equations and
`C_r = 4 pi r^2 rho/M`, with `T = 1 + Q`):

    (N1)  p = (Q-C)/u^2,   |p| < 1
    (N2)  a_c/a0 = p/(1-|p|) - T/u^2
    (N3)  rho = C_u/(4 pi u^2)
    (N4)  C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|) = -eta^2 u^2 p/(1-|p|)
    (N5)  (C_u/(eta^2 u^2))_u = -W'(p) = -p/(1-|p|)          [the F[C,Q] Euler equation]
    (N6)  psi_u = -eta^2 p/(1-|p|)                          [N4 divided by u^2; exact]

**The carrier-first inversion** (frozen; a literal identity): for any `C^2` carrier,
`B = (2 C_u/u - C_uu)/eta^2`, `p = B/(u^2 + |B|)`, `Q = C + u^2 p`; for that `Q`, (N4) holds identically at
every `u`. Writing `C` and `Q` as origin series fixes the class:

    (O1)  C = c2 u^2 + c3 u^3 + c4 u^4 + ...   with   c2 = 0,
    (O2)  q2 = beta/(1+|beta|),  beta = -4 c4 / eta^2     (exact; equivalently c4 = -eta^2 q2/(4(1-|q2|))),
    (O3)  q2 < 0  <=>  Q_u(0+) = 2 q2 < 0   (the core's charge density is negative at the origin),
    (O4)  rho(0+) = 3 c3/(4 pi) = psi(0)/(4 pi).

**The central-density/polarization identity** (frozen; from (N6) integrated over `[0, u_m]`):

    (I1)  3 c3 = psi(u_m) + eta^2 * int_0^{u_m} p/(1-|p|) du ,   psi(u_m) = (C_ann)_u(u_m)/u_m^2 .

(I1) is exact for every `C^2` carrier matched at `u_m`; carrier positivity at the origin (`c3 >= 0`) is
therefore equivalent to one integral inequality, and it is the criterion every member below is judged by.

**The annulus member** (`F_ann`). `F[C,Q]` on `[u1, U] = [0.12 x_ta, 3.5 x_ta]` with `C(u1) = C(U) = 0`, `Q`
the record's fitted charge (`M3` from the committed adopted layout plus the record's compensated shell table
for the 10.75 bin, minus the record's matched debit uniform in volume between 1.0 and 3.5 `x_ta`), `eta` at
the MKV1 benchmark `mu = 198/Mpc`. Re-solved in this lane (the F0 control). Its values at `u_m` — `C_m`,
`C'_m`, `C''_m`, `Q_m` — are the matching data. `u_m = 0.20 x_ta` is the record's FIRST shell outer edge
(`compensated.json` `shell_edges[1]`), frozen, not fitted.

**The FULL member.** `C = C_in` on `[0, u_m]`, `C = C_ann` on `[u_m, 3.5 x_ta]`; `Q = Q_in` on `[0, u_m]`,
`Q = Q_rec` on `[u_m, 3.5 x_ta]`. `Q` continuous at `u_m`; `Q_u` may jump there (a charge-density jump at a
record shell edge, the record's own convention); `C`, `C'`, `C''` continuous at `u_m` (Z8).

### The named inner families (each frozen, each with exactly one member per target `q2`)

All families are **carrier-first** (QW4's own convention): `C` is chosen, `Q = C + u^2 B/(u^2+|B|)` is its
derived source, so (N4) holds identically and no ODE is fitted. Every family imposes the same eight
conditions on the inner piece `C_in` on `[0, u_m]`, with `s = u/u_m`:

    (K1) C(0) = C_u(0) = C_uu(0) = 0                    (zero central mass; finite rho; c2 = 0)
    (K2) C_uuuu(0) = 24 c4,  c4 = -eta^2 q2/(4(1-|q2|)) (the target q2; O2)
    (K3) C(u_m) = C_m,  C_u(u_m) = C'_m                 (C, C' continuous at the join)
    (K4) Q(u_m) = Q_m                                   (C'' continuous at the join, by (N4))
    (K5) Q(0.12 x_ta) = Q_rec(0.12 x_ta)                (the record's FIRST shell increment unchanged)

- **F0 — the frozen degree-7 family (control and scan).** Exactly QW5_INNER_MATCH's construction and root
  rule: `C = sum_{k=0..7} a_k s^k`; (K1)-(K4) fix seven coefficients and leave `a_7` free; (K5) is solved as
  the scalar root of `Q_in(0.12 x_ta; a_7) - Q_rec(0.12 x_ta)` by scanning `a_7` over `[-1e7, 1e7]` on 20001
  equally spaced points, bracketing every sign change and refining with Brent to `rtol = xtol = 1e-15`; if
  several roots exist the one with the smallest `|a_7|` is taken; if none exists the member is NOT
  CONSTRUCTIBLE for that target. One member per target; no other freedom.
- **F1 — the polynomial family of degree `N` (`N = 8, 9, 10, 11, 12`).** `C = sum_{k=0..N} a_k s^k`; (K1)-(K4)
  fix seven coefficients and `a_4`, leaving `N-7` free coefficients. (K5) is imposed together with the
  **minimum-bending rule**: the member is the unique minimiser of `E[C] = int_0^{u_m} (C_uu(u))^2 du` over the
  affine set {(K1)-(K5)}. (K5) is nonlinear only through `|B|`; it is enforced by a frozen Newton correction
  on the linearised charge row to `|Q(u_m)/Q_m - 1| <= 1e-12` or 60 iterations, whichever comes first, and the
  achieved residual is reported. `N = 8..12` keeps the constraint-matrix condition number below `1e13`
  (checked and reported); **the monomial basis is a poor basis and this is the frozen cap.**
- **F2 — the quintic B-spline family (non-polynomial `C^4` splines).** `C` in the span of the quintic
  B-splines on `[0, u_m]` with clamped ends and the frozen interior knot sets
  `K14 = {0.10,0.25,0.40,0.50,0.60,0.70,0.80,0.90}`,
  `K16 = {0.05,0.15,...,0.95}` (10 knots),
  `K18 = {0.08,0.16,...,0.96}` (12 knots),
  `K22 = linspace(0.05,0.95,16)`, `K28 = linspace(0.05,0.95,22)`, `K34 = linspace(0.05,0.95,28)`,
  giving `n = 14, 16, 18, 22, 28, 34` basis functions and `n-8` free coefficients after (K1)-(K4). The member
  is the unique minimiser of the same `E[C]` subject to (K1)-(K5) (same Newton correction). This is the
  primary family: `E[C]` is a pure smoothness functional, blind to every test in §5.
- **F3 — the negative-density core that matches the annulus at `0.12 x_ta`.** `C` = the degree-6 polynomial on
  `[0, u1]` in `u` with `c2 = c4 = 0`-class origin data replaced by (K2) and with `C(u1) = 0`,
  `C_u(u1) = (C_ann)_u(u1)`, `C_uu(u1) = (C_ann)_uu(u1)` (the annulus's OWN inner face). Seven conditions,
  seven coefficients: one member per target, no freedom. Its charge at `u1` is `Q_rec(u1)` automatically, so
  the record's first shell is preserved by construction.

**Frozen target grid:** `q2 in {0, -1e-4, -1e-3, -3e-3, -5e-3, -1e-2, -2e-2, -5e-2, -1e-1}`.
**Frozen selection of the witness:** per family, the ADMISSIBLE target set is every grid target whose
member passes Z1a and Z2-Z8 on BOTH footings; the witness is the member with the largest `|q2|` in that set.
Per-family thresholds are bracketed by bisection on `q2` to `2e-6` between the last admissible and the first
inadmissible grid point.

## 4 · The frozen order

Z0 (control) -> Z1 -> Z3 -> Z2 -> Z4 -> Z5 -> Z6 -> Z8 -> Z7. `Z0` is a machinery control and aborts the
lane on FAIL. `Z3` (two-radius) is applied FIRST among the physical tests: before any lens projection,
before any mass-row scoring, before any use of the W1 machinery. `Z7` is last because it is the only test
that touches the record's projection machinery.

## 5 · Checks, thresholds, failure rules (measured value and threshold printed separately)

- **Z0 annulus control (machinery).** The annulus member re-solved in this lane reproduces the stored
  QW5_CARRIER_NONHELD numbers: `C(0.8 x_ta)` and `C(x_ta)` to relative `<= 1e-6`, and `C(3.5 x_ta) = 0` to
  `1e-9 max(1, Cmax)`. FAIL => lane aborted, no downstream member number reported.
- **Z1 charge-density sign.** Two clauses, both printed; only (a) is gated.
  - **(a) family sign (GATED).** On the inner pair: `|q2_fit - q2_target| <= 1e-9` where `q2_fit` is the
    `u^2` coefficient of a four-term `(u^2, u^3, u^4, u^5)` least-squares fit of `Q_in` on `u <= 1e-2 u_m`
    (residual printed); `|Q_in(0+)| <= 1e-15`; and `Q_u(0+) = 2 q2 < 0` — the core's charge density is
    NEGATIVE at the origin, which is the defining sign of the family and the whole point of the lane.
    Also printed: the extent `u_z` of the negative-charge-density interval `(0, u_z)` and the charge deficit
    `|min Q_in|`. FAIL => member REJECTED.
  - **(b) nonnegativity audit (NOT GATED, reported prominently).** `Q_u(u) >= -1e-12` on `[0, u_m]`, the
    QW5_INNER_MATCH C3 `Q_u >= 0` clause. This clause is logically incompatible with the lane's own family:
    by (O3) every `q2 < 0` member fails it at the origin. The lane therefore reports (b)'s measured minimum
    for every member AND reports the exact exclusion of the intersection family in §7 (N1). The clause is
    NOT carried as a gate, because carrying it would make the frozen question vacuous; both readings are
    printed with numbers so that nothing is hidden (DEPARTURES D1).
- **Z2 carrier positivity.** `rho >= -1e-15 max|rho|` on `(0, x_ta]`, 20001 nodes on the inner piece and
  40001 on the annulus piece, between knots included. FAIL => REJECTED with location and value.
- **Z3 the two-radius nondecreasing-carrier test FIRST** (before any lens projection), on the FULL member:
  on `[0.8 x_ta, x_ta]`, `rho >= -1e-15 max|rho|` on the dense composite grid and `C(x_ta) >= C(0.8 x_ta)`;
  the measured ratio `C(0.8 x_ta)/C(x_ta)` is printed. The held window `[64/125, 1]` is printed as a
  DIAGNOSTIC ONLY (it is a consequence of the held monotonicity and is not a non-held criterion). FAIL =>
  member REJECTED.
- **Z4 endpoints.** `C(0) = 0` (`|C| <= 1e-12`), `C(3.5 x_ta) = 0` (`|C| <= 1e-9 max(1, Cmax)`),
  `|p| < 1` at every node. Print `C(0.8 x_ta)`, `C(x_ta)`, `Cmax` and its location.
- **Z5 matched donors.** `|C(3.5 x_ta)| <= 1e-9 max(1, Cmax)` and the first zero `x_z` of `C_u` after the
  maximum satisfies `x_z >= x_ta` (the debit `rho < 0` confined outside turnaround, the record's "the debit
  starts at 1" convention).
- **Z6 held-equation audit.** `a_c/a0 = p/(1-|p|) - T/u^2`: report the fraction of nodes on `(0, x_ta]` with
  `|a_c|/a0 > 1e-6`, and the median and maximum on `[0.12 x_ta, x_ta]` (the origin divergence of `T/u^2` is
  reported as such, not as a gate). The member is NON-HELD iff the fraction is 1 and max `|a_c|/a0 > 1e-6`.
- **Z7 shell totals and the six W1 CENTRAL controls, both footings separately.** `|Q(u1) - Q_rec(u1)| <= 1e-9
  max(1, Q_rec(u1))` and `|Q(u_m) - Q_rec(u_m)| <= 1e-9 max(1, Q_rec(u_m))`; the member's charge increments
  over the record's 12 shell edges must equal the record's compensated table to `<= 1e-12` absolute; rebuild
  `responses.npz` by running the committed `astra_63_push/population.py` and `response.py` UNCHANGED into a
  scratch directory outside the repository (machinery control: the rebuilt base chi2 equals `variants.json`
  base chi2 to relative `<= 1e-6`, and the committed `shells.json` table reproduces the committed polynomial
  chi2 to relative `<= 1e-6`); the six rows must reproduce ONE_SHOT.md (70.591, 68.409, 72.352, 71.853,
  72.916, 68.451) to `<= 1e-3` and PASS the frozen line (`chi2 <= 73.68263852` and all five group `|z| <= 2`).
  These rows are CONTROLS, not evidence; in the non-held family `T = 1 + Q`, so the apparent mass IS the
  input charge. The uniform-projection diagnostic (one mass row applied to every body) is reported, NOT gated.
- **Z8 matching at the join.** `|C_in(u_m) - C_m| <= 1e-9 max(1, C_m)`;
  `|C_in_u(u_m) - C'_m| <= 1e-8 (1+|C'_m|)`; `|C_in_uu(u_m) - C''_m| <= 1e-6 (1+|C''_m|)`. FAIL => REJECTED.
- **Z9 twins/controls.** Each twin FAILS on content (the frozen check it attacks fires and rejects it);
  each control (the same procedure with the mutation undone) PASSES. A twin that passes means these
  criteria were wrong -> DEPARTURES.md and the twin reported prominently.
- **Z10 hygiene.** No absolute repo paths in committed files; every `.md`/`.out`/`.py` deliverable ends with
  the wave termination line; `_scratch/` is untracked and not committed; pathspec commits only.

## 6 · Diagnostics reported beside the battery (not gated)

`psi(0) = 3 c3`, `rho(0+)`, `min psi` and where; the identity residual `|3c3 - psi_m - eta^2 I|/(1+|3c3|)`
with `I = int p/(1-|p|) du`; `q3_fit`; `|p|max` and its location; `max|C_uuu|`, `max|C_uuuu|`; the condition
number of the constraint/KKT matrix and `max|a_k|`; the certificate premises `q = Q(0.96 x_ta)`, `T(x_ta)`,
`T-1-q`, `x_ta`, `b = eta x_ta`, `|p(x_ta)|`, `rho` on `[0.96 x_ta, x_ta]`, `C(x_ta)`; the truth value of
THEORY.md's `z'(0) >= z(0) > 0` premise; `f = -a_c/g` at `0.8 x_ta`, `x_ta`, `3.5 x_ta`.

## 7 · Words (frozen)

Per-check PASS/FAIL with measured value and threshold separate. Lane words, exactly: PROVED (scope) /
PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE, and the lane-level
**Q2<0 MEMBER / NO-GO (scoped) / OPEN (exact step)**.

- **Q2<0 MEMBER** is available only if a witness exists: a member with `q2 < 0` strictly (`|q2| >= 1e-3`,
  so that the result is not a perturbative token) in a family named in §3, passing Z1a and Z2-Z8 on BOTH
  footings, with C0/Z0/Z9/Z10 holding. Its scope statement must name: the target `q2`; the family and its
  member rule; `u_m = 0.20 x_ta`; the record's charge preserved at `0.12` and `0.20 x_ta`; MKV1 stiffness;
  that the central charge profile is a DATA INPUT the record does not supply; that the six W1 rows are
  controls only; and that Z1b is NOT satisfied (with N1 quoted).
- **NO-GO (scoped)** requires an explicit exclusion of a NAMED inner family, every member, with numbers:
  either an inequality that every member violates, or a complete per-member scan on the frozen grid with
  the threshold bracketed. The scope must say plainly what is NOT excluded.
- **OPEN (exact step)** otherwise, naming the step (no root; a required input missing; a measure-zero
  parameter choice) — never a silent PASS.

**The three exact results that are reported whatever the verdict** (each independently checkable):

- **(E1)** (I1) as an identity: `3 c3 = psi(u_m) + eta^2 int_0^{u_m} p/(1-|p|) du`, verified as a literal
  sympy zero and numerically to `<= 1e-13` relative on every constructed member.
- **(N1) PROVED**: the intersection family `{q2 < 0} INTERSECT {Q_u >= 0 on [0, u_m]}` is EMPTY, by
  `Q_u(0+) = 2 q2 < 0` for every `C^1` charge profile with a `q2 u^2` leading term (O3). Stated as a scoped
  no-go for that named family, with the inequality printed. This is the honest resolution of
  QW5_INNER_MATCH's `q2 = -1e-3` "sign clause" finding.
- **(N2) PROVED**: the family of inner carriers that match the annulus at `u1 = 0.12 x_ta` with `C`,
  `C'`, `C''` continuous AND `C_u >= 0` on `[0, u1]` is EMPTY: `C(0) = 0` and `C_u >= 0` give
  `C(u) <= C(u1) = 0`, hence `C == 0` on `[0,u1]`, hence `C_u(u1) = 0`, contradicting
  `(C_ann)_u(u1) != 0`. Every member of F3 therefore carries `rho < 0` in its core, and only the
  positivity-relaxed reading of "negative-density core" is available — which Z2 rejects.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
