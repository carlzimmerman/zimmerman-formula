# GRAVCERT — frozen criteria (committed alone, before any Lean file, script or number)

Lane GRAVCERT, 2026-12-11. Carl's decision (2026-12-11). Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED; footings never pooled; the cold component is cold dark energy.
Own folder only: `deepseek_push/AGENTS_2026_12_10/GRAVCERT/`. No network. The parent re-runs the build.

This file is written and committed alone, before any Lean module, build script, control script or computed number of
this lane. It freezes what would count as success and what would count as failure.

## 0. The question

Assemble the gravity sector's certification in one Lean module over ONE explicit premise structure (extending FPC1
A16's `FullPremises`): the action A -> the field equations (ELV1's Einstein), the FRW background (FPC1 A13), the
static sector (A15), the black-hole chart (BHS1's stealth Schwarzschild-de Sitter with the equation-level Hilbert
locator S18-chart modulo Carroll (4.66)), and the weak-field law (the QUMOND/AQUAL reduction). Attack the S18
horizon chart: a chart covering r = 2M, i.e. the Painleve-Gullstrand chart through the horizon for the stealth SdS
and the held clock's extension. The known obstruction (BHS1): the held clock has NO regular extension through the
Killing horizon (its leaves degenerate; the law's J stress behaves like `(2 M^2 a0^2/K) ln(r - 2M)` in EL_A and
EL_B, `bhs1_derive.out` lines 20-21); with mu_K != 0 the held clock is not a solution at all. If the horizon chart
is impossible for the held clock, that is a legitimate outcome and must be PROVED.

## 1. Deliverables (all inside this folder)

1. `GRAVCERT.md`: the master theorem's content, the premise list P1-P7 plus the classical theorems plus the
   S18-chart locator, the horizon chart result, the boundary of what the master covers, the word, the honest
   statement, and the controls.
2. Lean: `GRAVCERT.lean` (the master theorem `gravity_certified`), `GRAVCERT_Horizon.lean` (the horizon chart
   result: PG chart through r = 2M for the falling clock; the held-clock no-go), `GRAVCERT_Axioms.lean`.
3. Scripts: `build_grav cert.sh` (build from zero oleans, axioms, mutants), `grav cert_k0.py` (K0 anchors and K1
   planted control), MUTATE twin `.lean` files.
4. Measured outputs: build/axioms/mutant logs, K0/K1 JSON and logs.

## 2. The master theorem (frozen shape)

One structure `GRAVCERT.GravPremises extends FPC1Full.FullPremises`, one theorem

    theorem gravity_certified (F : GravPremises) : <the whole conjunction>

whose conclusion contains, at minimum, and each proved from the premises (never asserted):

- M1 `full_chain`: FPC1 A16's `FPC1Full.full_chain` at F (background block, clock block, static block for every
  background slot, the one-stiffness seam, the Jeans relation, A7's scope block).
- M2 `bh_chart`: BHS1 A6's `stealth_solves_A_hilbert` at F's chart data: the PG SdS stealth solution solves every
  Euler-Lagrange equation of (A) on D6(US) under the one named premise `HilbertVariation` (Carroll
  gr-qc/9712019v1 eq. (4.66)).
- M3 `bh_observables`: the BHS1 algebra at F's chart data: Killing horizon f(2M) = 0 at Lambda = 0; sound horizon
  location and uniqueness; photon sphere 3M; shadow b = 3 sqrt 3 M; r_M identity. No numeric value is invented;
  every statement is BHS1's Lean theorem at F's G, a0, M, Lambda.
- M4 `weak_field`: the AQUAL/QUMOND reduction in the form the record has it (FPC1 A5's `L5_link` and the law; the
  static block and `ScopeHolds` carry it). The master states it as a conjunct; it is not re-derived.
- M5 `horizon`: the horizon chart result of section 3 (closed for the falling clock, impossible for the held clock).

The premise list is explicit in `GRAVCERT.md` as P1-P7 + the classical theorems + the S18-chart locator, and in
Lean as a Prop `P1_P7 F` proved from the fields of `GravPremises`. No premise is a Lean `axiom`; the only statement
outside Lean is the cited Carroll (4.66), carried as the field `hilbert`.

## 3. The horizon chart (frozen shape)

The chart domain frozen here is `Uall = {r | 0 < r}` (with `0 < sin theta`, off the axis). On it the PG chart is

    ds^2 = -(1 - v^2) dT^2 + 2 v dT dr + dr^2 + r^2 dOmega^2,
    v = s sqrt(2M/r + Lambda r^2/3),  1 - v^2 = f = 1 - 2M/r - Lambda r^2/3,

for M > 0, Lambda >= 0, s = +-1. The frozen claims:

- H1 `pg_chart_through_horizon`: at every point of D6(Uall), including every r with f(r) = 0 and the interior
  f(r) < 0, the metric is nondegenerate (det = -r^4 sin^2 theta), the written inverse is the inverse, Q = 1, the
  clock T is in free fall, and the stealth solution solves the field equations (`SolvesA` unter the same
  `HilbertVariation` locator, extended to the larger domain — a restriction of the same equation (4.66)).
- H2 `falling_clock_unit`: the falling clock's unit tangent u = dT normalised, u = d_T - v d_r, has g(u,u) = -1 at
  every r > 0, in particular at f = 0; its components are finite there (v = 1 at the Schwarzschild horizon).
- H3 `held_clock_no_regular_extension`: the held clock is a unit timelike vector parallel to the static Killing
  field K = d_T; g(K,K) = -f; at every f = 0 the only vectors parallel to K are null (norm 0), so no regular unit
  timelike held clock exists there. This is the degeneracy proof, in Lean.
- H4 `held_J_stress_diverges`: for the held clock on Schwarzschild (Lambda = 0, h' = 0, e^{2A} = e^{-2B} = f),
  the law's J stress term `r^2 J(sigma)`, `sigma = f'/(2 sqrt f)`, `J(sigma) = (a0^2/K)(sigma/a0 -
  log(1 + sigma/a0))`, is unbounded as r -> 2M+ (Tendsto atTop). The sharper leading coefficient
  `2 M^2 a0^2/K` in `ln(r - 2M)` is BHS1's sympy result (`bhs1_derive.out` lines 20-21); it is quoted, not
  re-derived in Lean.
- H5 `what_covers`: the exact chart/clock combination that covers the horizon is the PG chart with the FALLING
  clock (H1-H2). For the HELD clock no chart does (H3); and with the law on and mu_K != 0 the held clock is not a
  solution at all (FPC1 A5 `L5_cold_iff_muK_zero`, FPC1BH `no_third_static_option`). Hence a law-bearing static
  hole has no horizon-regular chart, while the stealth solution does.

The physicist's guess frozen before proof: H1 and H2 hold (the PG chart is regular at f = 0); H3 holds (the static
Killing field is null at the horizon, so the held clock cannot be unit timelike); H4 holds (the J stress diverges,
with BHS1's recorded logarithmic leading term). If any of these is false, the failure is reported and the word is
downgraded, not repaired.

## 4. The word (frozen rule)

- **GRAVITY CERTIFIED** iff (i) the master theorem compiles from `GravPremises` with the explicit P1-P7 list and the
  one cited locator; (ii) the horizon chart is CLOSED for the falling clock and PROVED IMPOSSIBLE for the held
  clock; (iii) all controls pass (K0 exact, K1 caught, MUTATE every master claim's negation fails, zero sorry,
  standard axioms only, build from zero oleans).
- **CERTIFIED ON ITS CHART** iff the master theorem stands but the horizon remains open, with the exact
  obstruction stated.
- If the master does not compile, or a control fails, the word is not either of these; the failure is reported.

## 5. Controls (frozen)

- K0: the record's Lean anchors are exact: `FPC1Full.full_chain` (its statement), BHS1's `stealth_covariant`,
  `stealth_solves_A_hilbert`, `killing_horizon`, `sound_horizon`, `photon_sphere`, `shadow_b`, `rM_unit`,
  `lawJ_deriv`, `one_sub_f_nonneg`, `pg_norm`, and the S18-chart locator docstring containing "4.66". K0 passes
  only if each name/statement is found and the S18-chart statement is exactly the one quoted in `GRAVCERT.md`.
- K1: a planted theorem is caught. In a temporary copy of the master module, one premise is strengthened to a false
  claim (or one consequence weakened to a claim the premises do not give) and the build must fail; the clean build
  must pass. K1 fails if the planted twin compiles.
- MUTATE: for each master claim M1-M5, a twin with the claim negated (or with a wrong constant/sign/parameter) must
  fail to compile. The mutants are compiled against the clean oleans; the import must resolve and the failure must
  be on the planted claim, not on a missing import.
- Axioms: every declaration of the GRAVCERT modules `#print axioms`; zero `sorryAx`; only `propext`,
  `Classical.choice`, `Quot.sound`. No `sorry`, no `axiom`, no `native_decide` in the GRAVCERT sources.
- Build from zero oleans: the script deletes its own olean directory and rebuilds every dependency (FPC1 chain,
  BHS1 A5/A6 modules) and the GRAVCERT modules from source. Peak RSS is reported; cap 12 GB.

## 6. Boundary (frozen, to be restated in the result)

The master theorem covers, conditionally: the FRW background on I, the clock on it, the static spherical sector
with the law, the seam, the Jeans relation, the PG SdS black-hole chart between the horizons AND (with H1) through
the horizon and the interior for the falling clock, the black-hole observables, and the weak-field AQUAL/QUMOND
reduction as the record has it.

It does NOT cover: the held-clock horizon chart (H3-H4: impossible); the R^3 existence row S2b (the 3-D
existence/coercivity obstruction; SPINE3's sharp replacement is quoted, not used); the P-sector row S12d (the P18
routes; no route is adopted); the shell row S14b; the gate card (data comparison); and the three constants stay
FITTED (kappa = 1/2, X = 5.41, L*).

## 7. Hygiene

- Own folder only. Never edit FPC1, BHS1, BHR1, DRV1, ELV1 or `lakefile.toml`; compile them unedited into this
  folder's `_build`.
- No network. No number invented: every numeric value in `GRAVCERT.md` is either from the record (quoted with its
  file/line) or computed by a control script whose output is included.
- Footings never pooled: the master is stated for every footing; the BH sector carries its own mass and ties only
  G and a0 to the chain's (one footing at a time).
- kappa = 1/2, 5.41 and L* stay FITTED; no gate word is changed; nothing is adopted.

Frozen. Carl's decision (2026-12-11).
