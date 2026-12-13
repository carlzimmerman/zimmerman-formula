# QW5_CAUSTIC_TRANSPORT — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_CAUSTIC_TRANSPORT`, wave 2026-12-12. Resumed from
the committed on-disk state of rescue `6ba8c354e1` (committed as found, no word claimed
there). Frozen by `FROZEN_CRITERIA.md` and `AMENDMENT_A1/A2/A3`, all committed before any
number existed and unedited here. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; the canonical and alt footings are never pooled.

## 1. The answer

**CAUSTIC TRANSPORT PROVED (scope).**

Scope, exactly as frozen: *finite shell measure (D1/D2), C^1 and indicator tests, per-shell
mass conservation; the refinement limit of the device measure (D2 with N -> infinity) is
named OPEN below and is not used by any statement or number of this lane.*

P1-P9 and P10 all pass (section 6). The two supplementary exact identities for S2 and S3c
(D1-D4) also pass with residuals exactly zero. The verbatim rule is §6: PROVED (scope) iff
P1-P9 PASS and P10 PASS; S4d is, by the frozen design, a certificate on the exact quadratic
map (P5) under its frozen hypothesis `A != 0`, not a Lean statement — disclosed in
DEPARTURES §5 and in `verdict.certificate_carries` of the results JSON. No word is written
for the record.

## 2. The identity, stated

**Objects.** At time `t` the device state is a finite index set `I` with masses `m_i > 0`
(constant in `t`: the label charge) and radii `r_i(t) > 0`. The object is the finite
positive measure

    mu_t = sum_i m_i delta_{r_i(t)}                                             (D2)

on `(0, inf)`, paired with a test `psi` by `<mu_t, psi> = sum_i m_i psi(r_i(t))` (D3). The
enclosed charge is `Q(t; R) = <mu_t, chi_R>` with the **inclusive** indicator `r_i <= R`
counts (D4): at a fold a shell sits on the surface and the strict convention would return
zero there by construction.

**S2 — the distributional transport identity.** For every `zeta in C_c^1((t0,t1))` and
`psi in C^1((0,inf))`,

    - int zeta'(t) <mu_t, psi> dt = int zeta(t) <mu_t, v psi'> dt,               (S2)

i.e. `d_t mu + d_r (v mu) = 0` in `D'((0,inf) x (t0,t1))`, with
`(v mu)_t = sum_i m_i v_i(t) delta_{r_i(t)}` and `v_i = r_i'`. No smoothness of the
spatial distribution is used — the fold shell is an atom like every other. Per shell this
is integration by parts with no boundary term:

    int zeta' psi(r_i) dt + int zeta psi'(r_i) r_i' dt = 0.

**S1 — the smooth-test form.** For `psi in C^1`, `d/dt <mu_t,psi> = <mu_t, v psi'>`, and
exactly, with `xi_i` between `r_i(t0)` and `r_i(t1)`,

    <mu_{t1},psi> - <mu_{t0},psi> = sum_i m_i psi'(xi_i) (r_i(t1) - r_i(t0)).

**S3a — the count ledger.** For arbitrary `R_k` and arbitrary shell trajectories,

    Q(t_{k+1}; R_{k+1}) - Q(t_k; R_k) = q_in,k - q_out,k,                          (S3a)

with no remainder: the change of the enclosed charge is the mass that entered minus the
mass that left, the masses summed over crossing events inside the output interval (a shell
that leaves and returns contributes both; the side-set net is the same net).

**S3c — the distributional content of the ledger.** If `r_i, R in C^1` with finitely many
crossing instants `t_i` and `r_i'(t_i) != R'(t_i)`, then as distributions

    dQ/dt = sum_i m_i sigma_i delta(t - t_i),  sigma_i = sign(R'(t_i) - r_i'(t_i));  (S3c)

if `r_i'(t_i) = R'(t_i)` (the fold shell, tangent to the surface) the shell contributes
**no jump**. Equivalently, against a `C_c^1` test,
`-int zeta'(t) Q(t) dt = sum_i m_i sigma_i zeta(t_i)`.

**The correspondence.** S3a is exactly S3c evaluated on the indicator test: the count
ledger and the distributional jump formula are the same finite sum of the same atom weights
`sigma_i m_i` over the same crossing events. S3a is the discrete statement (proved for the
indicator by finite algebra); S3c is its `C^1`-test form; neither carries a density. This is
the precise correspondence the lane question asks for, and it is exact, not asymptotic.

## 3. The count ledger is exactly the identity on indicator tests

- **Lean, S3a.** `ledger_exact` proves `Q_1 - Q_0 = q_in - q_out` for an arbitrary finite
  shell set with no remainder; `ledger_telescope` integrates it over a partition;
  `single_crossing_in` / `single_crossing_out` prove that one crossing moves `Q` by exactly
  `+-m`. `enclosed_strict_add_surface` isolates what the strict convention drops: exactly
  the atoms on the surface.
- **Exact rational witness (P2).** Twelve random configurations (nine shells, exact
  rational masses and radii, ties `r_i = R` at `t0` and `t1` included) plus one shell that
  leaves and returns: `(Q_1 - Q_0) - (q_in - q_out) = 0` **exactly** on every draw, in
  `Fraction` arithmetic; max |residual| = 0.
- **The record replay (P3).** The committed `QW5_G0B_SURFACE` `P7_rows` (six cells) satisfy
  `Delta Q = q_in - q_out` to at most `1.36e-14` relative (values 5.02e-15..1.36e-14),
  with `Q <= q_total` everywhere. Gross/net is 106.9..199.1: the ledger closes only
  because crossing events with both signs are counted, which is exactly the atom sum.
- **The jump formula (S3c, Lean).** `shell_jump_leaving` and `shell_jump_entering` prove
  the `-delta` / `+delta` atom of one crossing; `shell_no_jump_inside` and
  `shell_no_jump_outside` prove that a shell that stays on one side — including the
  tangential fold shell — contributes nothing; `shell_jump_any` covers the four cases and
  `ledger_jumps` assembles the finite sum over the shell set. Against a `C_c^1` test the
  identity is `-int zeta' Q = sum_i m_i sigma_i zeta(t_i)`.
- **Exact jump certificate (D1-D3).** On the analytic fold flow the label trajectories are
  linear in `t`, so every crossing instant is rational: `t_c = 4/(1+2 lambda)` for the
  inner shells of configuration C1. D2 checks six (window, test) pairs with exact
  `Fraction` integrals and exact atom sums: every residual is 0, with 9, 48 and 112
  crossing events in the three windows and exactly one tangency (the fold shell
  `lambda = 1/2`, whose distance to the surface is identically zero). D2b checks a shell
  with two crossings (entering then leaving): `-int zeta' Q = 42/5 = sum sigma m zeta(t)`.
  D3 checks ten consecutive output steps of `[2.0, 2.1]`: `Delta Q = sum sigma m` exactly
  on every step, total `Delta Q = -77/1000` (47 inner shells carrying 0.047, plus the
  delivered shell carrying 0.03, in exact agreement with the crossings).
- **Where the mass sits.** The fold shell contributes its mass `m` to `Q` at every time
  and **no atom in time**: `r(t) - R(t) = 0` identically for `lambda = 1/2` under the
  frozen flow and surface. This is the S3c tangency, and the reason the fold is invisible
  to the ledger's rate while it is visible in the level.

## 4. The fold: why the smooth-band formula fails

**What the smooth formula assumes (S5).** The absolutely continuous statement is
`dQ/dt = 4 pi R^2 rho(R) (Rdot - v(R)) + S`. For a measure with an atomic part the mixed
statement is

    dQ/dt = 4 pi R^2 rho(R)(Rdot - v(R)) + sum_j a_j sigma_j delta(t - t_j) + S.     (S5)

At a caustic the first term is **absent** — there is no `rho(R)` — and the second is the
whole content. The band estimator `I_w` substitutes `m_band/V(w)` for the nonexistent
`rho(R)` and `v_out` for `v(R)`: it reads the band, not the surface.

**Why there is no `rho(R)` (S4).** With the label grid `X_i` and `J_i = (r_{i+1} - r_i)/
(X_{i+1} - X_i)`, a fold is `J_{i-1} J_i < 0`; at it `J = 0` while `Delta m` stays fixed.
The density reading `N = Delta m/(J Delta lambda)` has no finite solution at `J = 0`,
`Delta m != 0` (`no_density_at_fold`; P4(a): exhaustive scan, required `N` grows like
`1/J` through `-4.3e5` at `J = 1e-6` and diverges). The Eulerian density **is not a
function** there: the measure carries an atom (a delta of weight `m` at the fold radius),
which is the precise sense in which "the density develops a delta because the Jacobian
vanishes". For the device's finite measure this is exact: every shell is an atom, and at
the fold the fold shell's atom sits on the surface (`mu_t = sum m_i delta_{r_i}`).

**The measure-valued density at the fold (shell sums).** The only density this lane
uses is the band shell sum `N_out(w) = (sum_{i in B_w(R)} m_i)/V(w)`. At a fold the sum is
carried by the fold shell; with the band holding exactly that shell, `N_out = m/V(w)` — a
pure shell sum, with no pointwise `rho(R)` behind it. The exact band law and its `1/w`
divergence are below.

**The three divergence laws, and which one the record shows.**

- **Discrete one-shell law (S4c).** A band `[R,(1+w)R]` holding exactly the fold shell of
  mass `m` has `N_out = m/V(w)`, `V(w) = (4 pi/3) R^3 ((1+w)^3 - 1)`, and
  `N_out w <= m/(4 pi R^3)`: `N_out -> inf` like `1/w`. Exact: `N_out V(w)/m = 1` to
  machine precision for every `w`; `N_out w 4 pi R^3/m = 3w/((1+w)^3 - 1)` in
  `[3/7, 1] = [0.428571, 0.999001]`; local secant exponent `-1.001442` over
  `w in [1e-3, 2e-3]`, global diagnostic `-1.021136` over `[1e-3, 1e-1]` (the cubic term).
  This is `band_density_divergence` in Lean.
- **Continuum non-degenerate quadratic fold (S4d).** For
  `r(lambda) = r_* + A (lambda-lambda_*)^2 (1 + O(|lambda-lambda_*|))`, `A != 0`, and a
  smooth label density `w(lambda_*) > 0`, the Eulerian density is the cusp
  `rho(r) = (w(lambda_*)/(4 pi r_*^2 sqrt(|A|))) (r-r_*)^(-1/2) (1 + O((r-r_*)^(1/2)))`,
  `M(r) - M(r_*) = O((r-r_*)^(1/2))`, and the band density `Nbar(w) ~ w^(-1/2)`. P5: with
  the exact cusp `rho = (1/4 pi r^2) sum_roots w(lambda)/|r'(lambda)|`, two weight
  functions and two curvatures give log-log slopes `-0.497264` (`A = -1`) and `-0.495856`
  (`A = -3/2`), and the measured coefficient over the predicted is `0.99999996` at
  `delta = 1e-10`. The formula is exact; the hypothesis `A != 0` is frozen, not proved for
  the device (section 7).
- **The record's ladder (P7).** Six cells, three widths 0.05/0.10/0.20: the absolute
  ratios fall 4788.6 -> 1921.3 -> 818.0, 14314.8 -> 6850.5 -> 3114.6,
  2659.3 -> 1421.9 -> 691.5, 5775.9 -> 2348.4 -> 1013.2, 3511.2 -> 1855.5 -> 841.6,
  21768.7 -> 10403.0 -> 4805.6. Spans 3.846..5.854 (frozen threshold `>= 3`), local
  exponents 0.972, 1.100, 1.275, 1.030, 1.090, 1.256 (frozen band `[0.8, 1.3]`). These are
  the fingerprint of the **discrete `1/w` law**, not the continuum `w^(-1/2)`: at N = 2400
  the band at the fold holds a few shells.

**The synthetic fold (P6, A2/A3).** Configuration C1 (the fold shell on the surface plus
one exterior "passing" shell in the band) at the fold instant `t_k = 2.0`: the
instantaneous flux gives `|F_w Delta T/Delta Q| = 38.065` at `w = 0.05`, with log-log
exponent `-1.0722` over `w in [0.02, 0.2]`; the cadence-integrated reading (A2) gives
16.161; both exceed the frozen `>= 10`. With the exterior shell removed (C0) the band holds
only the fold shell, whose velocity equals `Rdot` exactly: `|F| = 0` while the exact
ledger still moves by `-9.0e-3` (the nine inner shells leaving the surface). That is the
mechanism, printed: the estimator reads the exterior shell, not the surface, and with the
exterior removed it reads nothing at all even though charge is crossing.

**Where the estimator is right (P8, P9).** Off the caustic the same estimator is not
broken. QW4's corrected K4 at the record's `R_3` is reproduced from the six committed CSD1
S-cos runs with this lane's own D8 implementation: ratios 0.912320, 1.006778, 0.995155,
0.916959, 0.971896, 0.968746 (deviation from QW4's stored values 0), slipped form
<= 0.4281. And for an absolutely continuous density the Reynolds identity
`dQ/dt = 4 pi R^2 rho(R,t)(Rdot + aR)` holds with relative residual `9.61e-13` (order 3.98)
and the shell discretisation converges at order 2.00. The formula fails only where the
surface sits on a caustic.

## 5. What Lean carries

`QW5CT_Core.lean` (+ `QW5CT_Witness.lean`) builds from source into an empty folder outside
the repository, with the record's lake build folder off `LEAN_PATH`, one process at a time.
The frozen twelve names are all present; S2 and S3c were added (DEPARTURES §1).

| statement | Lean names |
|---|---|
| S1 smooth-test transport | `pairing_change_mvt`, `pairing_transport` |
| S2 distributional form | `shell_weak_form`, `pairing_weak_form` (def `pairingV`) |
| S3a ledger | `ledger_exact`, `ledger_telescope`, `enclosed_strict_add_surface` |
| S3b single crossing | `single_crossing_in`, `single_crossing_out` |
| S3c jump formula | `shell_jump_leaving`, `shell_jump_entering`, `shell_no_jump_inside`, `shell_no_jump_outside`, `shell_jump_any`, `ledger_jumps` |
| S4a atom on the surface | the def `pairing` / `enclosed` (the measure is a finite sum of atoms) |
| S4b no density at `J = 0` | `no_density_at_fold` |
| S4c one-shell band law | `band_density_divergence` |

Supporting lemmas: `pairing_linear`, `pairing_mono`, `pairing_const`,
`pairing_const_invariant`, `enclosed_eq_pairing`, `enclosed_nonneg`, `enclosed_le_total`,
`integral_congr_singleton`, `integral_Ici_step`, `step_integrable`.

The axiom report (`qw5_ct_axioms.out`) walks the environment under
`QW5.CausticTransport`: **30 theorems, non-standard 0**, every theorem's axioms exactly
`[propext, Classical.choice, Quot.sound]`; zero `sorry` warnings, zero errors. Twins 4/4
fail on content; controls 4/4 compile; the lane's Lean sources are unchanged before = after
(anchors). Peak resident memory is in `qw5_ct_build.out`. `QW5CT_Witness.lean` instantiates
the hypothesis sets: a three-shell rational configuration with a tie `r_i = R`, a leaving
and an entering crossing, `J = 0` with `dm != 0`, a band inequality, S1, S2 and S3c
examples.

**S4d is not in Lean.** It is the continuum asymptotic formula on the exact quadratic map,
carried by P5 under its frozen hypothesis (`A != 0`, `w(lambda_*) > 0`); the lane does not
claim it as a Lean theorem. This is the one certificate-carried statement of S1-S4, and it
is named in DEPARTURES §5.

**S3c scope in Lean.** The Lean theorems prove one crossing per shell plus the no-jump /
tangency cases and the finite sum over shells. The frozen S3c sentence allows finitely many
crossings per shell; that general case is the finite sum of the one-crossing terms over the
crossing intervals, certified exactly here for two crossings of one shell (D2b) and for 112
crossing events across the C1 shells (D2/D3). The partition induction itself is not
formalized; see DEPARTURES §2.

## 6. Checks

Every check prints `[name] measured / threshold / PASS|FAIL` in its capture. The values:

| check | measured | threshold | result |
|---|---|---|---|
| P1 S1 on the analytic fold flow | worst d/dt 3.49e-12 (order 4.00); integrated 4.29e-15; MVT 1.95e-16 over 2401 shells | <= 1e-8, order >= 1.8; >= 1e-10 MVT | PASS |
| P2 S3a exact rational | 12/12 draws residual exactly 0; leave-and-return exact 0 | exactly 0 | PASS |
| P3 record ledger replay | max relative residual 1.36e-14 over 6 cells; `Q <= q_total` | <= 1e-12 | PASS |
| P4 S4b/S4c | no `N` at `J = 0` (residual `-dm`); `N_out V/m = 1`; range `[0.428571, 0.999001]`; local exponent `-1.001442` | no finite `N`; 1e-12; `[3/7,1]`; `[-1.01,-0.99]` | PASS |
| P5 S4d cusp | slopes `-0.497264`, `-0.495856`; coefficient ratio `0.99999996` | `-0.5 +- 0.01`; `[0.99,1.01]` | PASS |
| P6 smooth-band failure | exponent `-1.0722`; `|F DeltaT/DeltaQ| = 38.065` (integrated 16.161); C0 `|F| = 0` | `[-1.1,-0.9]`; `>= 10` both readings; `<= 1e-12` | PASS |
| P7 record ladder | spans 3.846..5.854; exponents 0.972..1.275, monotone every cell | span `>= 3`; exponent `[0.8,1.3]` | PASS |
| P8 QW4 K4 reproduction | corrected ratios 0.912320..1.006778; max deviation 0; max slipped 0.4281 | `[0.75,1.25]`; `<= 5e-3`; `<= 0.65` | PASS |
| P9 a.c. control | worst relative residual 9.61e-13 (order 3.98); discretisation order 2.00 | `<= 1e-9`, order >= 1.9; order >= 1.9 | PASS |
| D1 S2 exact | 3 polynomial tests, 25 shells incl. the fold shell; sympy and rational residuals all exactly 0 | exactly 0 | PASS |
| D2 S3c exact | 3 windows x 2 tests; residuals all exactly 0; 9/48/112 crossings; 1 tangency each; fold shell tangent at 2, 2.02, 2.1, 2.25 | exactly 0 | PASS |
| D2b S3c two crossings | `-int zeta' Q = 42/5 = sum sigma m zeta(t)`, residual 0 | exactly 0 | PASS |
| D3 ledger = atom sum | 10 output steps of `[2.0,2.1]`; every residual exactly 0; total `Delta Q = -77/1000` | exactly 0 | PASS |
| D4 independent quadrature | relative difference `2.39e-59` at 60 digits | `<= 1e-40` | PASS |
| P10 Lean | see section 5 and `qw5_ct_build.out`: modules QW5CT_Core and QW5CT_Witness exit 0, errors 0, sorry-warnings 0; AUDIT 30 theorems, non-standard 0; Lean twins 4/4 fail, controls 4/4 compile; Python twins 4/4 fail, controls 4/4 pass; anchors unchanged; `QW5_CAUSTIC_TRANSPORT BUILD OK` | zero errors/sorry; axioms exactly standard; twins/controls; anchors; BUILD OK | PASS |

## 7. What this lane does not claim (frozen scope)

1. **It does not identify the refinement limit.** That the `N -> infinity` limit of the
   device's shell measures exists and equals a continuum multi-stream (phase-space) measure
   is QW5_G0B_SURFACE's open step 1 and is **OPEN** here. No statement or number of this
   lane uses it.
2. **It does not re-measure `D_3`, does not move G0b, and does not re-run the 2400-shell
   device.** The record numbers (count ledger, band ratios, QW4 ratios) are read from
   committed files and re-checked, never replaced.
3. **It does not prove that the device's fold is exactly quadratic.** S4d is stated under
   the hypothesis `A != 0`, `w(lambda_*) > 0`; the exact quadratic map verifies the
   formula, and the device's own fold measure (`J_min -> 0`, single argmin cell) is cited,
   not upgraded to a proof of non-degeneracy.
4. **It does not touch the fitted numbers.** 5.41 and L* stay FITTED; kappa = 1/2; the
   canonical (`a0 = 9.3603e-11 m s^-2`) and alt (`1.1312e-10`) footings are never pooled.
5. **S4d is certificate-carried, not Lean.** See DEPARTURES §5. The word is written under
   the literal §6 rule (P1-P9 and P10 pass); the certificate status of S4d is disclosed,
   not hidden.

## 8. Open steps

1. **The refinement limit** (D2 with `N -> infinity`): existence and identification with a
   multi-stream measure. Named OPEN; not used.
2. **The device's fold regularity**: whether the actual fold is non-degenerate quadratic
   (`A != 0`) is not proved; the formula and its exponent are verified on the exact
   quadratic map only.
3. **Multi-crossing Lean formalization**: S3c is Lean-carried for one crossing per shell
   plus the no-jump cases; the finite-multiplicity statement is certified exactly (D2b,
   D2, D3) but its partition induction is not formalized in Lean.
4. **The real device's caustic phase/history**: the oscillating single-shell caustic of
   QW5_G0B_SURFACE and the label-charge caveat behind the fold are unchanged, read-only
   inputs; no re-measurement here.

## 9. Discipline

Pathspec commits only; `git diff --cached --name-status` before every commit; no foreign
file staged; no history rewritten; `_scratch/` and `__pycache__/` untracked; no absolute
repo paths in committed captures; no network. The result commit follows the frozen
deliverables. `FROZEN_CRITERIA.md` and `AMENDMENT_A1/A2/A3` are untouched.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
