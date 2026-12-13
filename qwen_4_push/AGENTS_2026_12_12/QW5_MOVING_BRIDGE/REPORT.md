# QW5_MOVING_BRIDGE — REPORT

Lane QW5_MOVING_BRIDGE, qwen_4_push wave 2026-12-12 (WAVE5.md, CLOSURE step 4).
FROZEN_CRITERIA.md commit 314a6dc89e (frozen, not edited). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2. P14 and P16 are postulates pending screen
selection.

## 0. The words this lane claims

- **BRIDGE INDEPENDENTLY VERIFIED.** astra_63_push/Bridge.lean (commit a1c1173e52) rebuilt from
  source in a fresh object directory outside the repo with `-DwarningAsError=true`: exit 0, zero
  warnings, zero errors; every theorem under `Astra63.Bridge` (3) reports exactly
  `[propext, Classical.choice, Quot.sound]`, non-standard 0; both twins regenerated fresh by this
  lane FAIL on content (error inside the twin file, `ring failed` at 67:4 of each twin); the
  unchanged control compiles; bridge_examples.py exits 0 and every one of its exact checks passes;
  the record sources are byte-unchanged before = after. My own exact rational recomputation of the
  example numbers agrees with bridge_examples.py fraction-for-fraction. **No discrepancy found**
  (section 2).
- **PREMISES = NAMED OBLIGATIONS (exact).** The reverse direction (moving spherical P != 0
  solution -> H1-H6) does not close from the action as it stands. Exactly one named obligation
  remains, printed in section 3 with its Lean signature: the moving **P-elimination** — the
  first-order signed law and the signed force law. With it, **H3 is derived and Lean-proved**
  (`QW5.h3_sform`) and **H4b is derived** (`QW5.antitone_of_density`); H1 is class regularity; the
  other six rows are free data or definitions. The composed chain
  `QW5.solution_to_infall : 99/100 <= f` consumes `Astra63.Bridge.spherical` exactly as handed
  off and is axiom-clean.
- **No NO-GO fired.** The two H2 normalizations are not contradictory: they coincide at s = 0 and,
  combined in the interior away from s = 0, they force p = 0 — which is a theorem
  (`QW5.h2_exclusive`), not a contradiction of the record, and is exactly the reason they are
  never combined.

## 1. What was asked, and what the record already proved

WAVE5.md dispatched this lane to state and prove the bridge H1-H6 -> Astra63.Unheld.snapshot.
While this lane was freezing its criteria, astra_63_push/Bridge.lean landed (commit a1c1173e52)
proving that implication in Lean: `Astra63.Bridge.fromRadial` (`smooth`, `edge`, `cap`, `radial`,
`order`, `mono`, `inner`, `outer`, bounds, `force` => `99/100 <= f`), `.frozen` (the literal six
premises) and `.spherical` (H2 in the physical u^2 normalization). The parent re-aimed this lane
(frozen into FROZEN_CRITERIA.md section 0 before any work): do not re-prove that direction; audit
it independently, and attack the remaining CLOSURE step-4 gap — the OTHER direction. This report
is that work.

## 2. Task A — independent audit of astra_63_push/Bridge.lean

`qw5_audit_bridge.py <empty dir outside the repo>` (fresh object directory, one Lean process at a
time, nice -n 10, LEAN_NUM_THREADS=2, `-DwarningAsError=true`, the record lake build folder OFF
LEAN_PATH; Unheld and Bridge compiled from source). Captures: `qw5_audit_bridge.out`,
`qw5_bridge_axioms.out`, `qw5_bridge_twins.out`, `qw5_bridge_examples.out`, `qw5_bridge_exact.out`.
The record's own script `astra_63_push/check_bridge.sh` was additionally executed as-is; its
verbatim output is `qw5_check_bridge_sh.out` (temp path sanitised to `<tmp>`).

| check | this lane's fresh run | codex's claim (WAVE4_CLOSE.md / README) | verdict |
|---|---|---|---|
| Unheld.lean from source, warnings as errors | exit 0, 0 warnings, 0 errors, 2 s | implicit | MATCH |
| Bridge.lean from source, warnings as errors | exit 0, 0 warnings, 0 errors, 4 s | "fresh build with warnings as errors" | MATCH |
| axioms per theorem | fromRadial / frozen / spherical each `[propext, Classical.choice, Quot.sound]`; AUDIT Astra63.Bridge: theorems 3, non-standard 0 | "all three bridge declarations report only propext, Classical.choice and Quot.sound" | MATCH |
| twin Sign, `(1-|p s|) -> (1+|p s|)` (3 substitutions) | exit 1, `ring failed` at `QW5_BRIDGE_TWIN_Sign.lean:67:4` | must fail at the radial substitution | MATCH |
| twin Planar, `" + 2*deriv C s/(1-s)"` removed (3 substitutions) | exit 1, `ring failed` at `QW5_BRIDGE_TWIN_Planar.lean:67:4` | must fail | MATCH |
| control (byte copy of Bridge.lean, sha256 f968baef…74dc) | exit 0 | must compile | MATCH |
| bridge_examples.py | exit 0; `frozen T = 119920665327/1003520002 f = 2398412804779999/2398413306540000`; `spherical T = 240343090655/2007040004 f = 2403430404789999/2403430906550000`; both "all exact checks passed" | exact examples at b = 200, x = 112, q = 118, p = 1/(1+b^2 x^2) | MATCH |
| this lane's own exact recomputation | p = 1/501760001; frozen T = 119920665327/1003520002 = 119.500025, f = 2398412804779999/2398413306540000; spherical T = 240343090655/2007040004 = 119.750025, f = 2403430404789999/2403430906550000; T−1−q = 0.500025 / 0.750025; crossed residuals at u = 24/25 = +614656/313600000625 / −614656/313600000625; f − 99/100 = 1.000e-02 both | — | MATCH, fraction-for-fraction |
| record script check_bridge.sh as-is | exit 0; 16/16, 14/16, 14/16, 15/16, 13/16 | "16/16 unchanged, 14/16 sign, 14/16 spherical divergence, 15/16 inner flux, 13/16 volume weight" | MATCH |
| anchors | Unheld.lean 56e6c246…43120, Bridge.lean f968baef…74dc unchanged | — | unchanged |

**Discrepancies: none.** Every number codex published reproduces to the last digit in this lane's
own exact arithmetic, and the four claims (warning-as-error build, standard axioms, twins failing
on content, examples separating the two normalizations) all hold on a fresh run. Peak RSS of the
audit run: 2,444,361,728 bytes (qw5_audit_bridge.out, the committed run of record).

**One qualification on reading `Bridge.frozen` (not a discrepancy, a scope statement).** Its H2
field is the frozen literal interior identity `p x^2 = Q - C`. A physical moving solution
satisfies that identity only at s = 0 (section 4). `Bridge.frozen` is therefore a formal
conditional about a premise set, not a claim that a physical solution satisfies all of its interior
fields; `Bridge.spherical` is the interface a moving solution can satisfy. `fromRadial` consumes
H2 only through `edge` at s = 0 and `cap` (|p| < 1) — which is why both interfaces reach the same
conclusion.

## 3. Task B — the reverse direction: solution -> H1-H6 premises

### 3.1 The frozen slice images and what the derivation consumes

The frozen H1-H6 (QW4_MOVING_ACTION/FROZEN_CRITERIA.md section 2, verbatim in this lane's
FROZEN_CRITERIA.md section 1) are the premises. The reverse direction starts from the moving
spherical P != 0 slice of QW4_MOVING_ACTION, whose local equations (astra_63_push/THEORY.md,
"The calculation") are

    (T1) p = (Q - C)/(local radius)^2,  |p| < 1          signed law, LOCAL radius r = R u
    (T2) S_s = -R(a_c + g) = -R a0 p/(1-|p|) = R (K/mu^2) rho_s     force law + rho-lock (QW4 B3)
    (T3) C_s = -4 pi R^3 u^2 rho / M                        C_r = 4 pi r^2 rho / M
    (T4) K = 4 pi G, b = mu R, x^2 = R^2 a0/(G M), u = 1 - s, r = R u

### 3.2 H2 correction (carried, proved, and enforced)

The physical interior identity with the fixed outer x = R/r_M is **p x^2 u^2 = Q - C** (local
radius xu; already used by `Astra63.Moving`'s `hP`). The frozen literal **p x^2 = Q - C** is its
u = 1 (s = 0) instance. Both are carried as separate interfaces:
`QW5.h2_edge` (at u = 1 they are the same instance) and `QW5.h2_exclusive` (if both interior
identities hold at a point with s != 0 and x != 0, then p s = 0). Consequence, stated plainly: a
solution with nonzero polarization satisfies the frozen H2 only at the outer edge; the physical
interior law is the u^2 form. The two are never combined away from s = 0 anywhere in this lane's
Lean.

### 3.3 H3 is derived and Lean-proved

`QW5.h3_sform` (with `QW5.hasDerivAt_chargeRate`), standard axioms:

    deriv (deriv C) s + 2 * deriv C s / (1 - s) = -b^2 * (Q s - C s) / (1 - |p s|)

from (T3) as the functional charge identity `deriv C = chargeRate M R rho`, `HasDerivAt rho rho'`,
(T2) in the image `rho' t = (mu^2 R a0/K) (p t/(1-|p t|))`, the physical signed law
`Q t - C t = p t x^2 (1-t)^2`, the subcap `|p| < 1`, and (T4) as the three constant identities
`K = 4 pi G`, `b = mu R`, `x^2 = R^2 a0/(G M)`. The algebra is exact: differentiating the charge
identity gives `C'' + 2C'/u = -4 pi R^3 u^2 rho'/M`; with (T2) and `4 pi R^2 a0/(K M) = x^2` (which
is (T4)) it is `-mu^2 R^2 x^2 u^2 p/(1-|p|) = -b^2 (Q-C)/(1-|p|)`. Nothing else is used.

`QW5.antitone_of_density`: with the same charge identity, `rho >= 0` on I implies
`deriv C t <= 0` on the interior and `AntitoneOn C I` — the H4b / C_r >= 0 row.

`QW5.solution_to_infall` composes them with `Astra63.Bridge.spherical` (record, consumed as handed
off, not reproved) and concludes `99/100 <= f` from: H1 (`h2C`), the charge identity, `rho`/`rho'`,
the physical signed law, the force law, `|p| < 1`, `rho >= 0`, `q <= Q`, `C(1/25) >= 0`,
`Q(0) = T-1`, the four numeric bounds and the f-definition. Non-vacuity: **two** witnesses —
`QW5.witness_solution_to_infall` (Lean: the constant model C = Q = 118, rho = 0, p = 0, f = 1,
exact rationals b = 200, x = 112, q = 118, T = 119 ≥ 119, gap = 0; it certifies satisfiability
only) and the **nonzero-polarization** model (bridge_examples spherical family: p = 1/501760001,
positive density, T = 119.750025, f = 0.99999979, crossed residual −614656/313600000625) which is
certified in exact rational arithmetic by `qw5_audit_bridge.py`, **not in Lean**. The Lean side of
the witness is degenerate in the polarization; that limit is named in DEPARTURES D4.

### 3.4 The named obligation, exact statement

One obligation, printed with its Lean signature:

    -- the moving P-elimination: the first-order signed law,
    hsigned : ∀ s ∈ I, p s * x ^ 2 * (1 - s) ^ 2 = Q s - C s
    -- and the signed force law (= rho-lock B3 composed with S_r = a0 p/(1-|p|)),
    hforce  : ∀ t ∈ I, rho' t = (mu ^ 2 * R * a0 / K) * (p t / (1 - |p t|))

Both are the images of ONE identification: EL_P (and its first-order truncation) of the covariant
P != 0 density -> `p = (Q-C)/x_local^2` and `S_r = a0 p/(1-|p|) = -(K/mu^2) rho_r`. QW4_MOVING_ACTION
certified that EL_P is third order (its B5; capture qw4_covariant_control.out, re-run fresh in
this lane, section 4), so the first-order signed law is not read off from the action as it stands.
This is QW4_MOVING_ACTION REPORT section 7 item 2 — unchanged by this lane. Note the asymmetry: the
rho-lock half (QW4 B3, `S = -K rho/mu^2`) IS available in Lean in the record (QW4_SphAction
`lock_iff`); the force-law half is not.

### 3.5 The provenance table (all twelve rows)

| H row | tag | reason | Lean |
|---|---|---|---|
| H1 smoothness | CLASS-REGULARITY | no equation supplies smoothness; scope is "smooth interior fields" (THEORY.md) | `h2C` of `solution_to_infall` |
| H2a signed law, physical `p x^2 u^2 = Q-C` | NAMED-OBLIGATION | the P-elimination (QW4 §7.2; B5 third order) | `hsigned` |
| H2a signed law, frozen `p x^2 = Q-C` | NAMED-OBLIGATION (edge instance only) | equals the physical form at u = 1; both interior ⇒ p = 0 | `QW5.h2_edge`, `QW5.h2_exclusive` |
| H2b `|p| < 1` | FREE-DATA (admissibility) | restriction on the class | `hcap` |
| H3 radial equation | DERIVED-SLICE (modulo T1, T2) | Lean: charge identity + force law + signed law + T4 | `QW5.h3_sform` |
| H4a `q <= Q` | FREE-DATA (definition of q) | "q any lower bound on Q" | `hq` |
| H4b C nonincreasing / C_r >= 0 | DERIVED-SLICE from `rho >= 0` | Lean: `deriv C <= 0` ⇒ antitone | `QW5.antitone_of_density` |
| H4c `C(1/25) >= 0` | FREE-DATA (inner-face carrier) | THEORY.md "Suppose C >= 0 at the inner face" | `hinner` |
| H5a `Q(0) = T-1` | FREE-DATA (definition of T) | convention | `hQ0` |
| H5b numeric bounds | FREE-DATA (grid data) | external; reproduced by unheld.py, exact certificate in QW4 §3 (not refitted) | `hb200 hx112 hT119 hq120 hgap` |
| H6 f-definition | FREE-DATA (definition of f) | the inward acceleration fraction; = p(0)x^2 by h2_edge | `h6` |
| (rho >= 0 itself) | FREE-DATA (physicality) | nonnegative carrier density | `hdens` |

Tag counts: DERIVED-SLICE 2, NAMED-OBLIGATION 2, CLASS-REGULARITY 1, FREE-DATA 6. So: **nothing
in H1-H6 is derivable from the action without the P-elimination** except the two rows whose
*equations* are already the P-elimination's outputs; and with the P-elimination both H3 and H4b are
derived, in Lean.

### 3.6 The certificate's consumption list — supplied or not

| consumed | supplied? | where |
|---|---|---|
| enclosed clock charge with Q(0) = T−1, q ≤ Q | YES | H4a + H5a (free data) -> `solution_to_infall` |
| the clock-charge **evolution** law dQ/dt = 4 pi R^2 N (Rdot−v)/M | **NO — not consumed** | `Unheld.snapshot` / `Bridge.spherical` are fixed-time statements; the moving-surface law is CHAIN step 3 / G0b (QW4 B8, zero-centre-current) and is outside this certificate. Nothing about it is claimed here. |
| T(R) ≥ 119 | YES | H5b grid: 119.97225 canonical / 120.00570 alt (unheld.py replay); exact rationals in QW4 §3 |
| T−1−q ≤ 1.04 | YES | H5b: 0.01728 / 0.00725 / 0.02785 canonical; 0.00131 / −0.00596 / 0.00844 alt |
| x(R) ≥ 112 | YES | H5b: 112.124741687 canonical / 123.272717361 alt (QW4 §3 exact certificate) |
| q ≤ 120 | YES | H5b: 118.94440 … 119.01166 (unheld.py replay) |
| b = mu R ≥ 200 | YES | H5b: 203.178876 canonical / 203.197918 alt (QW4 §3 exact certificate) |
| z'' ≥ (b^2 + 2/u^2) z | YES at J = 0 | `h3_sform` + `rho >= 0` + the branch C(0) < q (equivalently `Unheld.radial`'s cleared form). With a retained inner flux J > 0 it is **NOT** supplied: the direction needs J ≤ 0 (twin T3 fails on content) |
| z'(0) ≥ z(0) > 0 | CONDITIONAL | z'(0) ≥ z(0) is C_r ≥ 0 at s = 0 (H4b), unconditional; z(0) = q − C(0) > 0 only on the shortfall branch C(0) < q. `Unheld.retention` handles the other branch (q − C ≤ 1/10) without z. |

The numeric row in full (this lane's replay of astra_63_push/unheld.py, `qw5_unheld_replay.out`;
footings separate, never pooled):

| variant | footing | R/Mpc | b = 198R | q = T(0.96R) | T(R) | T−1−q | lower f |
|---|---|---|---|---|---|---|---|
| c | canonical | 1.02616 | 203.179 | 118.95497 | 119.97225 | 0.01728 | 0.990915 |
| m | canonical | 1.02616 | 203.179 | 118.96500 | 119.97225 | 0.00725 | 0.990998 |
| p | canonical | 1.02616 | 203.179 | 118.94440 | 119.97225 | 0.02785 | 0.990827 |
| c | alt | 1.02625 | 203.198 | 119.00439 | 120.00570 | 0.00131 | 0.991051 |
| m | alt | 1.02625 | 203.198 | 119.01166 | 120.00570 | −0.00596 | 0.991111 |
| p | alt | 1.02625 | 203.198 | 118.99726 | 120.00570 | 0.00844 | 0.990991 |

All six rows satisfy b ≥ 200, T ≥ 119, q ≤ 120, T−1−q ≤ 1.04 and f ≥ 99/100 (`unheld_all_bounds_hold
= true` in the results JSON). The exact rational certificate for the same six rows is
QW4_MOVING_ACTION §3 (158/158 checks, not refitted here).

## 4. Task C — fresh covariant captures (repaired script)

`qw5_covariant_recheck.py` is a **byte-identical copy** of
`qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/qw4_covariant_lift.py`, sha256
`df31d49d023ba40a69f4107293939cebf93baa6b7250c3eff9cdfe6969a71a30` for both files (checked at
copy time). It was run fresh in this lane; the captures below are **this run's**, not any other
session's:

| mode | checks | failed checks | exit |
|---|---|---|---|
| control | 16/16 | none | 0 |
| `--mutate-sign` | 14/16 | B2, B4 | 1 |
| `--mutate-2over` | 14/16 | B2, B4 | 1 |
| `--mutate-flux` | 15/16 | B8d | 1 |
| `--mutate-measure` | 13/16 | B2, B3, B4 | 1 |

The line-66 unpack repair is on disk as described by QW4 DEPARTURES D3 (`G, K, mu, Lam, a0, M =
sp.symbols("G K mu Lam a0 M", positive=True)`, six names); the script starts and all five modes
behave as frozen. **No discrepancy** against QW4_MOVING_ACTION's REPORT section 1, and the
record's `check_bridge.sh` reproduces the same five counts. Captures:
`qw5_covariant_recheck_{control,sign,2over,flux,measure}.out`.

## 5. Lean build of this lane

Wall-clock cells below are the committed capture's own values (they vary run to run).

`qw5_build.py <empty dir outside the repo>`: record modules Unheld, Bridge and the lane module
QW5_Premises compiled from source, `-DwarningAsError=true`, one process at a time, record lake
build folder off LEAN_PATH. Captures `qw5_build.out`, `qw5_axioms.out`, `qw5_twins.out`,
`qw5_anchors.out`.

| module | exit | wall | errors | warnings | sorry warnings |
|---|---|---|---|---|---|
| astra_63_push/Unheld.lean | 0 | 8 s | 0 | 0 | 0 |
| astra_63_push/Bridge.lean | 0 | 3 s | 0 | 0 | 0 |
| QW5_Premises | 0 | 2 s | 0 | 0 | 0 |

Axioms: AUDIT QW5 theorems 8, non-standard 0 (every theorem
`[propext, Classical.choice, Quot.sound]`); AUDIT Astra63.Bridge theorems 3, non-standard 0;
AUDIT Astra63.Unheld theorems 5, non-standard 0. Source scan over the lane modules: 0 code lines
containing sorry / admit / axiom / native_decide / unsafe / implemented_by.

Twins (each must fail on content; controls compile):

| twin | mutation | exit | error inside the twin file |
|---|---|---|---|
| QW5_TWIN_Sign | H3 conclusion `(1-|p s|)` -> `(1+|p s|)` | 1 | `unsolved goals` at 83:88 |
| QW5_TWIN_Planar | spherical term `+ 2*deriv C s/(1-s)` removed | 1 | `rewrite` failed at 95:10 (the mutated H3 no longer matches its own deduction) |
| QW5_TWIN_Flux | nonzero inner flux `+ J` added to the H3 conclusion | 1 | `unsolved goals` at 83:92 |
| QW5_BRIDGE_TWIN_Sign | Bridge harness, sign reversed | 1 | `ring failed` at 67:4 |
| QW5_BRIDGE_TWIN_Planar | Bridge harness, 2/r term removed | 1 | `ring failed` at 67:4 |
| controls (4: three byte copies of QW5_Premises.lean + byte copy of Bridge.lean) | — | 0 | compile as required |

Twins failing as required 5/5; controls compiling 4/4. Record anchors: Unheld.lean 56e6c246…43120
and Bridge.lean f968baef…74dc unchanged before = after. Peak resident memory of the build
(maximum over child processes, ru_maxrss): 2,756,804,608 bytes (qw5_build.out, the committed
run of record; the figure varies with the OS page cache and is reported per run). The run ends **QW5 BUILD OK**
(`qw5_build.out`).

## 6. Files and rerun commands (repo-relative)

- `qw5_audit_bridge.py <empty dir outside repo>` — task A audit (exit 0, `QW5 BRIDGE AUDIT OK`).
- `qw5_build.py <empty dir outside repo>` — lane build (exit 0, `QW5 BUILD OK`).
- `qw5_make_twins.py` — regenerates the three QW5 twins and their controls from QW5_Premises.lean.
- `qw5_covariant_recheck.py` — byte copy of the repaired QW4 script:
  `python3 -B qw5_covariant_recheck.py` (control, 16/16) and `--mutate-{sign,2over,flux,measure}`
  (each exit 1).
- `qw5_results.py` — assembles QW5_MOVING_BRIDGE_results.json from the captures only.
- `QW5_Premises.lean` — the reverse direction (namespace QW5); twins/ and twins/controls/.
- Captures: `qw5_audit_bridge.out`, `qw5_bridge_axioms.out`, `qw5_bridge_twins.out`,
  `qw5_bridge_examples.out`, `qw5_bridge_exact.out`, `qw5_check_bridge_sh.out`,
  `qw5_build.out`, `qw5_axioms.out`, `qw5_twins.out`, `qw5_anchors.out`,
  `qw5_covariant_recheck_{control,sign,2over,flux,measure}.out`, `qw5_unheld_replay.out`.

## 7. Remaining open steps (named, no closure claimed)

1. **The moving P-elimination** (the one named obligation of section 3.4): identify the
   first-order truncation of EL_P of the covariant P != 0 density with the signed law
   `p = (Q-C)/x_local^2` and the force law `S_r = a0 p/(1-|p|)`. QW4 B5 shows EL_P is third order;
   SRA1's static Legendre-value elimination is the static analogue only. Until this closes, H2a and
   H3 are not derivable from the action, and the certificate's premise set is not established for
   any physical solution.
2. **A nonzero-polarization model IN LEAN.** This lane's Lean witness is the constant model
   (p ≡ 0). The nonzero-polarization instance exists only in exact rational arithmetic
   (`qw5_bridge_exact.out`). Formalizing a C^2 nonzero-p model with the charge identity
   `deriv C = chargeRate M R rho` is the next Lean step (the derivative-of-a-cubic computation is
   the mechanical part).
3. **The clock-charge evolution law** (dQ/dt = 4 pi R^2 N (Rdot − v)/M, QW4 B8 with zero centre
   current) is not consumed by the fixed-time certificate and is not touched here; it is the G0b
   subject (astra_63_push/CLOSURE.md section 1 item 3; instructions_from_astra/01_TASKS.md
   section 1).
4. **The centre-flux constant J.** The frozen rule "J retained until regularity removes it" is
   exercised only as a mutation (twin T3): the H3 derivation is the J = 0 case, and the comparison
   direction survives a retained flux only for J ≤ 0. A derivation with J carried as a premise and
   `J <= 0` (or J = 0 at a regular centre) proved from regularity is OPEN.
5. **Nonvacuity of the full theory** (CHAIN step 5): existence over a time interval and a
   formation history. Untouched; the witnesses here are local examples, not solutions.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
