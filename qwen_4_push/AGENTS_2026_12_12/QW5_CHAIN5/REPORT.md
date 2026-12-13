# QW5_CHAIN5 · REPORT

Lane QW5_CHAIN5, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit
`343038b039` (committed ALONE, before any script, number, Lean file or build output existed in this
folder). Branch main; pathspec commits only. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. P14 and P16 are postulates pending screen selection.

## 0 · Verdict

**Lane word: PROVED MODULO one named step (exact).**

The one named step, verbatim:

> **`ShortTimeCoupledSolution`** — for the member's slice data `(Qm, Cm)` — `Cm` of class `C^2` on
> `[u1,u2]`, `|pm| < 1`, and the certificate's data rows at tau = 0 — there are `eps > 0` and jointly
> `C^1` fields `Q`, `V`, `C` on `[0,eps) x [u1,u2]` solving THEORY.md's M1-M4 in the refined u-form
> with `Q(0,.) = Qm`, `V(0,.) = 0`, `C(0,.) = Cm`.

Everything else CHAIN step 5 asks for is Lean-proved from source in this lane:
the algebraic core (charge conservation along labels, the flow law, the dQ/dtau surface law, the
current, the velocity), the constraint solved in u for any continuous source (Green kernel;
uniqueness and existence — so the constraint block is an ODE, not a BVP obstruction), the s↔u
dictionary that turns the refined constraint into the certificate's H3 at every tau, the certificate
composition with `Astra63.Bridge.spherical` at every tau (structural rows supplied by the moving
equations, data rows printed), and a non-vacuity witness that is **genuinely moving**
(`V_tau(0,u) = -B0 u != 0`), not merely a static solution.

Two findings move the frozen text, neither of which changes a gate word:

1. **D1 — the printed `LocalMovingContinuation` has the wrong sign on the carrier term.** The
   printed text is `deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u = ...`; the u-form of
   THEORY.md's M4 (`C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|)`, i.e. `C_uu - 2 C_u/u = -eta^2 ...`),
   and its s-form image in `Bridge.lean`'s own H3, both give `- 2 C_u/u`. The printed `+2` is the
   s-form's `+2 C_s/(1-s)` with the sign of that term flipped in transcription. Lean proves both
   directions: the cubic zero-polarization family satisfies the refined constraint identically
   (residual `0`) and the printed one with residual `12 B u != 0`; and the s↔u dictionary maps the
   refined form to H3 exactly (`h3_at_s`). The lane carries BOTH defs
   (`LocalMovingContinuationPrinted`, `LocalMovingContinuation`) and every theorem uses the refined
   one; twin T2 restores the printed sign and FAILS on content.
2. **The member's data are `P != 0`.** The non-vacuity witness lives at `P == 0` (zero
   polarization), the boundary of the target class; it proves the statement form is inhabited and
   that a genuinely moving continuation exists on a nonempty subclass, not that the member's
   `P != 0` slice continues. That is why the word is neither CONTINUATION PROVED nor OPEN.

## 1 · The frozen statement (as QW5_CERT_MOTION section 5 printed it), and the refined one

The printed signature, carried unchanged as `LocalMovingContinuationPrinted` (a `def : Prop`, never
an axiom; nothing depends on it):

```
def LocalMovingContinuation (Qm : R -> R) (eta u1 u2 : R) : Prop :=
  exists eps : R, 0 < eps and exists Q V C : R -> R -> R,
    (forall u in Icc u1 u2, Q 0 u = Qm u) and
    (forall u in Icc u1 u2, V 0 u = 0) and
    (forall tau in Ico 0 eps, forall u in Icc u1 u2,
      HasDerivAt (fun t => Q t u) (-(V tau u * deriv (Q tau) u)) tau) and
    (forall tau in Ico 0 eps, forall u in Icc u1 u2,
      HasDerivAt (fun t => V t u)
        ((Q tau u - C tau u)/u^2/(1 - |(Q tau u - C tau u)/u^2|)
          - (1 + Q tau u)/u^2 - V tau u * deriv (V tau) u) tau) and
    (forall tau in Ico 0 eps, forall u in Icc u1 u2,
      deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u
        = -eta^2 * (Q tau u - C tau u)/(1 - |(Q tau u - C tau u)/u^2|)) and
    (forall tau in Ico 0 eps, forall u in Icc u1 u2, |(Q tau u - C tau u)/u^2| < 1)
```

The refined `LocalMovingContinuation` differs in exactly one symbol (`- 2 * deriv (C tau) u / u`)
and is factored through the predicate `MovingFields` over the quantified fields, so that
`localMovingContinuation_iff` restates the existential without changing its content. The frozen
statement is the refined one in every theorem of this lane (D1).

## 2 · What is proved, exactly

### 2.1 A1 — velocity and current (`QW5Chain5Core`)

- `velocity_of_transport : Qu ≠ 0 → Qt + V * Qu = 0 → V = -Qt / Qu`.
- `current_eq : u ≠ 0 → Qu = 4 pi u^2 N → N ≠ 0 → N * (-Qt/Qu) = -Qt/(4 pi u^2)`;
  `current_zero : V = 0 → (Qu/(4 pi u^2)) * V = 0`.

### 2.2 A2 — charge conservation along labels (`charge_conserved_on_labels`)

From the two partial derivatives (everywhere) and joint continuity of the partials at the point
(the C^1 class clause, D8), the bivariate chain rule `bivariate_hasDerivAt` gives
`d/dt Q(t, X t) = Q_tau + Q_u X'`; with `X' = V(tau, X)` and the transport identity,
`HasDerivAt (fun t => Q t (X t)) 0 tau`. The enclosed charge of a label is constant — a theorem,
not a restatement.

### 2.3 A3 — the moving-surface law (`surface_law`, `surface_law_comoving`, `surface_law_static`)

`d/dtau Q(tau, U tau) = 4 pi U^2 N (Udot - V(U))` for a surface with speed `Udot`; on a comoving
surface (`Udot = V(U)`) it is `0` exactly (the centre current `J0` is the separate boundary term and
vanishes for a regular centre); at the member's slice (`V = 0`, `Udot = 0`) it is `0` exactly — the
printed nonvacuity sentence's `dQ/dtau` identity, now a theorem.

### 2.4 A4 — the constraint is an ODE in u, with no solvability obstruction (`QW5Chain5Fields`)

- `constraint_green` (uniqueness): every `C` with `HasDerivAt (deriv C) (f u + 2 deriv C u/u) u` on
  `[u1,u2]` satisfies `deriv C u = u^2 (deriv C u1/u1^2 + ∫_{u1}^{u} f s/s^2 ds)` (FTC-2 on
  `(C_u/u^2)' = f/u^2`).
- `constraint_exists` (existence): for every source continuous at positive `u` and every Cauchy data
  `(c1, e1)` there is `C` with `C u1 = c1`, `deriv C u1 = e1` and the ODE holding on all of
  `[u1,u2]` — built explicitly as `C u = c1 + ∫_{u1}^u D`, `D u = u^2 (e1/u1^2 + ∫ f/s^2)`
  (`hasDerivAt_primitive_pos`).

So the carrier equation contributes no existence obstruction of its own; only the coupled
transport/force system can (section 3).

### 2.5 A5 — the s↔u dictionary, and H3 at every tau (`deriv_reflect`, `deriv2_reflect`, `h3_at_s`)

With `r = r_M x (1 - s)`, i.e. `u = x (1 - s)`: `C_s = -x C_u`, `C_ss = x^2 C_uu`, `1 - s = u/x`,
so `x^2 (C_uu - 2 C_u/u) = C_ss + 2 C_s/(1-s)`. `h3_at_s` therefore derives the certificate's H3
`C_ss + 2 C_s/(1-s) = -b^2 (Q-C)/(1-|p|)` at every `s` from the refined constraint at
`u = x (1-s)` with `b = eta x`. sympy S3a: residual exactly `0`. (With the printed `+2` the image is
`x^2 (C_uu + 2 C_u/u)`, which is not H3 — S1b.)

### 2.6 A6 — the certificate applies at every tau (`QW5Chain5Cert`)

`certificate_at_tau` feeds `Astra63.Bridge.spherical` (consumed as handed off, not reproved) with:

| certificate row | source at tau |
|---|---|
| H1 `ContDiffAt ℝ 2 (s |-> C tau (x(1-s)))` | the carrier's class regularity `ContDiff ℝ 2 (C tau)` (D2) |
| H2 `p x^2 (1-s)^2 = Q - C` and `|p| < 1` | **structural**: the def's signed law with `p := (Q-C)/u^2`, and its cap (`h2a`, `h2b`) |
| H3 `C_ss + 2 C_s/(1-s) = -b^2 (Q-C)/(1-|p|)` | **structural**: A5 from the refined constraint (`h3`) |
| H4a `q <= Q`, H4b `C` antitone in s, H4c `C(1/25) >= 0` | data rows, per tau (D3) |
| H5a `Q(0) = T-1`, H5b numeric grid bounds | data rows, per tau (D3) |
| H6 `(1-f) T (1-|p(0)|) = p(0) x^2` | data row (definition of f), per tau (D3) |

`certificate_on_continuation` lifts this to `∀ tau ∈ Ico 0 eps, 99/100 <= f tau` for fields
satisfying `MovingFields` — the frozen statement's own body — and `exists_certified_on_continuation`
does the same from `LocalMovingContinuation` plus the per-tau data rows. This is the composition the
task asked for: the certificate closes on the motion side at every tau, not only at tau = 0.

### 2.7 W0/W1/W2 — non-vacuity

- `exists_continuation_const`: `Q = C = -1`, `V = 0` satisfies the refined statement for every `eta`
  and every annulus — the statement is satisfiable, never vacuous.
- `exists_cubic_solution`: Picard–Lindelöf (Mathlib `IsPicardLindelof`) for the polynomial system
  `alpha' = -(alpha^2 + B)`, `B' = -3 alpha B` with `alpha 0 = 0`, `B 0 = B0 > 0`, on a right
  interval of length `T = B0 / L`, `L = 22 B0^2 + 3 B0`, with the ball `a = 2 B0` and Lipschitz
  constant `K = 19 B0 + 1` (`cubicField_lipschitz`, `cubicField_norm_le`, `cubicField_bounds`).
- `exists_moving_continuation`: the cubic zero-polarization class `Q = C = -1 + B tau u^3`,
  `V = alpha tau u` satisfies the refined statement for every `eta`, every annulus and every
  `B0 > 0`; the signed law and cap are exact (`p = 0`), the radial equation is `0 = 0` for every
  `eta`, and transport/force reduce to the two ODEs (sympy S2a/S2b, residuals `0`).
- `witness_is_moving`: at `tau = 0` that witness has `V_tau(0,u) = -B0 u`, nonzero for every
  `u != 0` — a genuinely moving, non-held continuation, not a static one.
- `printed_constraint_fails_zeropolarization` (W2): for `C = Q = A + B u^3`, `B != 0`, `u != 0`, the
  printed constraint is FALSE (left side `12 B u`, right side `0`); `exists_printed_continuation_const`
  shows the printed statement is nonetheless satisfiable on the constant fields, so the printed text
  is not false but inconsistent with the record's own M4 on that family (D1).

## 3 · The one named step, and why it is not proved here

`ShortTimeCoupledSolution` (section 0) is the local classical existence of the coupled system
M1-M4 with the member's data. Its analytic content is a 1-D quasilinear hyperbolic system
(transport + Burgers-type momentum) coupled to a nonlocal-in-label constraint solved by an ODE in u
(A4). Proving it needs C^1 a priori estimates and a fixed point in a Banach space of C^1 fields with
the `|p| < 1` cap maintained; Mathlib has Picard–Lindelöf for Banach-space ODEs (the lane uses it
for the 2-D witness system) but no theory of quasilinear hyperbolic systems or of this
transport-plus-constraint coupling. It is stated in Lean as `def ShortTimeCoupledSolution : Prop`,
never as an axiom, and the only theorem depending on it is the implication
`localMovingContinuation_of_coupledSolution` (the named step implies the refined frozen statement,
which it does because it is strictly stronger: it also fixes `C(0) = Cm` and the joint C^1 class).
Nothing else in the lane touches it.

## 4 · Build, axioms, twins, controls, memory

- Build from source into an EMPTY folder OUTSIDE the repository, the record lake build folder OFF
  `LEAN_PATH`: Lean 4.34.0-rc2 (commit 6a10ac8c22beadecabdbb0919c2b50214762f91d), Mathlib
  85e3a25e006c35636f0e53b0e9296caca2685bc0. `-DwarningAsError=true`, one process at a time.
- Modules, exit 0, 0 errors, 0 warnings, 0 sorry-warnings (committed capture `qw5c5_lean.out`):
  `Unheld` (14.0 s), `Bridge` (2.3 s), `QW5Chain5Core` (28.2 s), `QW5Chain5Fields` (5.0 s),
  `QW5Chain5Cert` (5.0 s), `QW5Chain5Moving` (6.5 s). Wall times move a few seconds between runs;
  the module list, the exit codes and the audit do not.
- Axiom audit walking the environment: **AUDIT QW5Chain5: theorems 42, non-standard 0**;
  AUDIT Astra63.Bridge: theorems 3, non-standard 0; AUDIT Astra63.Unheld: theorems 5, non-standard 0.
  Every one of the 50 carries exactly `[propext, Classical.choice, Quot.sound]`.
- Twins 5/5 FAIL on content (T1 transport sign `linarith failed`; T2 printed `+2` unsolved goals;
  T3 surface law with the relative-motion `-V` dropped — the frozen class (c), D10 — type mismatch;
  T4 ODE sign `+3 alpha B` type mismatch; T5 cap dropped application mismatch); controls 5/5
  COMPILE.
- Record anchors (SHA-256 before = after): `Unheld.lean`
  56e6c24643d4e35b0c9d58b77db8e933b396577f1c3f82864226285288743120, `Bridge.lean`
  f968baefc88a46d83582c7edc3faff0b23994f86de1f40669f23b2bb5b7374dc — UNCHANGED.
- **Peak RSS: driver 18.19 MB; max single Lean child 5763.41 MB** (the Mathlib import; the
  identical run before the twin comment lines: 5765.39 MB).
- `QW5_CHAIN5 BUILD OK`.

## 5 · Numbers (each with its source)

| number | value | source |
|---|---|---|
| refined constraint residual on `C = Q = A + B u^3` | `0` exactly | `QW5C5_SYMBOLIC.out` S1a; Lean `refined_constraint_holds_zeropolarization` |
| printed constraint residual on the same family | `12 B u` (nonzero for `B, u != 0`) | S1b; Lean `printed_constraint_fails_zeropolarization` |
| transport reduction residual (cubic ansatz) | `0` (leaves `B' + 3 alpha B = 0`) | S2a |
| force reduction residual (cubic ansatz) | `0` (leaves `alpha' + alpha^2 + B = 0`) | S2b |
| H3 dictionary residual at `u = x(1-s)` | `0` | S3a; Lean `h3_at_s` |
| `(C_u/u^2)' - f/u^2` under the constraint | `0` | S4; Lean `constraint_green` |
| characteristic derivative under `X' = V`, `Q_tau = -V Q_u` | `0` | S5; Lean `charge_conserved_on_labels` |
| surface-law residual | `0` | S6; Lean `surface_law` |
| witness constants | `a = 2 B0`, `K = 19 B0 + 1`, `L = 22 B0^2 + 3 B0`, `T = B0 / L` | S8a/S8b; Lean `cubicField_lipschitz`, `cubicField_norm_le`, `exists_cubic_solution` |

No physical number is computed or reused: every theorem is dimensionless (`eta`, `b`, `x`, `Q`, `C`,
`p`, `tau`), no `a0` enters any Lean statement, and the two footings (canonical 9.3603e-11,
alt 1.1312e-10 m/s^2) never meet.

## 6 · Hypotheses actually used

THEORY.md's local non-held system and its M1-M4 (read-only `fbb4b0d5be`); the certificate
`Astra63.Bridge.spherical` (`a1c1173e52`) consumed exactly as handed off; the frozen printed
signature and its nonvacuity sentence (QW5_CERT_MOTION `73e6cb7388` / `c14d29ab66`); the
QW5_MOVING_BRIDGE premise typology (`f19121a4d0`); QW5_P_ELIM's signed law + force law reduction
(`475a76640d`); the member's six cells and its `P != 0` status (QW5_CARRIER_NONHELD `9db154b619`);
the record's own H1 class-regularity row for the carrier. Each theorem's Lean statement prints its
full hypothesis list; nothing is assumed silently.

## 7 · Open steps (named for the next wave)

1. **`ShortTimeCoupledSolution`** — the one named step: local classical existence for the coupled
   transport + force system with the member's `P != 0` slice as initial data (the constraint block
   is already reduced to an ODE by A4). Needs C^1 a priori estimates and a Banach fixed point with
   the cap maintained.
2. **Data-row tracking in tau.** A6 carries the certificate's data rows (H4a, H4b, H4c, H5b, H6) per
   tau; their persistence in tau is not proved. The margins at tau = 0 are read-only numbers from
   QW5_CERT_MOTION (gap `T-1-q` = 0.9940..1.0278 against 1.04; `C(0.96 x_ta)` = 117.942..118.010
   against 0; `q <= Q` with equality at the inner edge), so persistence is a continuity-plus-margin
   statement — but it is NOT formalized here (D3).
3. **The carrier's class regularity.** `ContDiff ℝ 2 (C tau)` is carried globally in u (stronger than
   the record's H1 on I); a C²-on-the-annulus version would need the local reflection lemmas (D2).
4. **The moving P-elimination** (unchanged, QW5_MOVING_BRIDGE section 3.4): the signed law and force
   law are THEORY.md's assumed local equations.
5. **The inner matching below 0.12 x_ta** (unchanged, QW5_CARRIER_NONHELD open item 1).
6. **The mu ladder** (unchanged): the moving derivation is stiffness-independent in form but the
   witness and the member are at mu = 198/Mpc only.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
