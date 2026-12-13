# QW4_CHART_DENSITY — FROZEN CRITERIA

Lane QW4_CHART_DENSITY, qwen_4_push wave 2026-12-11. Committed ALONE first, before any script, number,
Lean file or build output exists in this lane folder (the only prior content is `_scratch/`, the
inherited reading list of the stopped session — copied record sources and two scratch probes, not
committed, not deliverables).

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 0. The frozen question

SLP1's named open step 2 reads, verbatim from `closure_2026_12_11/SLP1_radial_slip/VERDICT.md`:

> **The unfixed-chart density.** That D is HIL1's chart density on ds^2 = -N^2 dt^2 + A^2 dr^2 + R^2 dOmega^2
> up to the divergence of (R^2 N' + 2 N R R')/A (the Ricci contraction with independent A and R), and the P
> domain, are checked only by the source's computer algebra (`slp1_source_sympy_check.out`), not in Lean.

and open step 3:

> **Sources set to zero.** Baryon radial pressure, any layer stress and the gamma term are set to 0. A source S in
> the radial equation changes the test to 2c/r + S = 0 and both TPS1 equations must be rederived with it.

This lane freezes two tasks.

**Task 1.** Derive the chart action density with N, A, R independent (no gauge fixing) in Lean, from the
record's own chart densities (`HIL1.LEH`, `BHS1.A5.pd`, `BHS1.A6.det4/gl/Sg`, `HIL1.RicG`), and prove it is
SLP1's `Dbulk` up to the divergence of (R^2 N' + 2 N R R')/A — the statement SLP1 could only cite. The
source's sympy self-check (`slp1_source_sympy_check.out`, the record's control) and this lane's own sympy
recomputation are the controls: the Lean density must agree with them on planted test points, reported as
exact rationals.

**Task 2.** Restore the three terms the static lanes set to zero — baryon radial pressure, layer (anisotropic)
stress, the gamma term — as far as provable, and report exactly which terms vanish at zero and what each adds
to the first-order radial equation. A partial restoration plus the precisely named remaining steps is an
acceptable outcome (honest OPEN); a silently dropped term is not.

## 1. What "no gauge fixing" means here (scope guard)

The chart is `x = (t, r, theta, phi)`, `ds^2 = -N^2 dt^2 + A^2 dr^2 + R^2 dOmega^2` with N, A, R three
independent positive C^2 functions of r, off the axis, `sin theta > 0`, clock tau = t. The inverse metric
field is `G^ab = diag(-N^-2, A^-2, R^-2, (R sin theta)^-2)`. Nothing is put equal (A != B, R != r B) before the
density is written; the isotropic slice is used only as a *specialisation* at the end, to tie the result to
SLP1/SRA1's proved density. A "gauge-fixed density presented as unfixed" is twin T1 and must fail.

## 2. Frozen statements (Lean, namespace `QW4CD`)

Definitions are frozen with this file; the statements below are the frozen targets (a later change of a
statement is a DEPARTURES entry, never silent).

| id | name | statement (frozen) |
|---|---|---|
| C1 | `sq3` | On `D6 U` with N, A, R > 0: `HIL1.sq (sG3 N A R) x = N (x 1) * A (x 1) * R (x 1)^2 * Real.sin (x 2)`. |
| C2 | `low3` | On `D6 U`: the record's lowered metric `HIL1.low (sG3 N A R) a b x` is `diag(-N^2, A^2, R^2, R^2 sin^2 theta)`, i.e. equals `lowcf` at the point (all 16 entries). |
| C3 | `Gam3` | On `D6 U`, all 64 entries: `HIL1.GamG (sG3 N A R) a b c x = Gamcf (n, n1, a, a1, rr, r1, theta) a b c` (closed form, independent of A, R beyond those slots). |
| C4 | `Ric3` | On `D6 U`, the four diagonal entries: `HIL1.RicG (sG3 N A R) b b x = Riccf (n, n1, n2, a, a1, a2, rr, r1, r2, theta) b`. |
| C5 | `Rs3` | On `D6 U`: `HIL1.RsG (sG3 N A R) x = RsU (n, n1, n2, a, a1, a2, rr, r1, r2)`, theta-free; `RsU` is the closed form transcribed from this lane's sympy recomputation (the same expression as the record's own `radial.py` contraction). |
| C6 | `ident3` | For all real slots: `n * a * rr^2 * (RsU ... / 2 - Lam) = gravU (Lam, n, n1, a, r1, rr) - fluxD (n, n1, n2, a, a1, rr, r1, r2)` where `gravU = n*(a + r1^2/a - Lam*a*rr^2) + 2*n1*rr*r1/a` and `fluxD = d/dr[(rr^2 n1 + 2 n rr r1)/a]` written out. Pure algebra, no hypotheses. |
| C7 | `leh3` | On `D6 U`, `K != 0`: `HIL1.LEH Lam K (sG3 N A R) x = Real.sin (x 2) * (gravU ... - fluxD ...) / (2 * K)`. |
| C8 | `chart_is_bulk` | On `D6 U`, `K != 0`: `2 * K * (HIL1.LEH Lam K (sG3 N A R) x + sqrt(-g) * Ldark) = Real.sin (x 2) * (SLP1.Dbulk a0 Lam mu n n1 a r1 rr - fluxD ...)`, with `Ldark` the record's dark matter density per sqrt(-g) at P eliminated at SRA1's Legendre value. |
| C9 | `a_slot3` | `a0, n, a > 0`: `HasDerivAt (fun x => SLP1.Dbulk a0 Lam mu n n1 x r1 rr) (n * SLP1.Erad a0 Lam mu n n1 a r1 rr) a` (reused from SLP1 L2, re-proved in this lane's own definitions). |
| C10 | `elA_chart` | On a C^2 profile: the A-slot Euler-Lagrange expression of the chart density equals `N * Erad` — the total-derivative piece `-fluxD` contributes only a total r-derivative, so it drops from the local equation. |
| C11 | `planted_dS` | At the planted de Sitter jet (r = 1, Lam = 9/4, n = 1/2, n1 = -3/2, n2 = -6, a = 2, a1 = 6, a2 = 60, rr = 1, r1 = 1, r2 = 0): `RsU = 9`, `gravU = -5/2`, `fluxD = -19/4`, `ident3` value `= 9/4` (= `n*a*rr^2*(RsU/2 - Lam)`). |
| C12 | `planted_flat` | At the planted flat jet (r = 2, Lam = 1, n = a = 1, all derivatives 0, rr = 2, r1 = 1, r2 = 0): `RsU = 0`, `gravU = -2`, `fluxD = 2`, identity value `= -4`. |
| C13 | `planted_G1` | At the planted generic rational jet G1 (slot values frozen in §5): `RsU` equals the exact rational printed by `cd_sympy_check.out`, and the identity holds there. |
| C14 | `E1_weak` | The first-order radial residual of the chart-derived equation is `SLP1.E1 Lam r phi1 psi1 = 2*r*(psi1 - phi1) - Lam*r^2` (derivative at eps = 0 of the A-slot residual on the weak family), for every mu and a0 > 0. |
| C15 | `baryon_src` | Conserved baryon fluid with number density `m = M/(a*rr^2)` and energy density `rho_b(m)`: the A-slot source is `2*K*n*rr^2*p_b` with `p_b = m*rho_b'(m) - rho_b(m)`; pressureless dust (`rho_b = c*m`) gives source identically 0. |
| C16 | `layer_src` | Stratified density `rho(m)`, `m = M*a^(-ar)*rr^(-br)`: A-slot source `2*K*rr^2*(ar*m*rho' - rho)`, R-slot source `2*K*(br*m*rho' - 2*rho)`; isotropic fluid is `(ar, br) = (1, 2)` and gives `p_r = p_t`; a layer with `br != 2*ar` is anisotropic and the A slot sees only its radial part. |
| C17 | `gamma_src` | The gamma term `-2*K*n*a*rr^2*gam*F(Pi)` adds to the A slot `-2*K*n*rr^2*gam*F(Pi) - 2*K*n*a*rr^2*gam*F'(Pi)*(dPi/da)`; at first order on the weak family with `p*` at its Legendre value it adds `-2*rr^2*gam*F'(0)*(phi1' + 2*phi1/r)` to the first-order radial residual. |
| C18 | `gamma_Aprime` | `dPi/da` (the A'-dependence of `Pi`) is not zero at the planted jet: the gamma term reintroduces `A''` into the A-slot equation, so that equation stops being algebraic in A. Witness value printed. |

## 3. Thresholds

Every Lean target is an exact identity — `ring`/`field_simp`/`norm_num`, no floats, no tolerance.
Planting thresholds: C11, C12, C13 are equalities of exact rationals to the literal values in §5.
Sympy cross-check: exact rational arithmetic; the relative deviation of the sympy identity residual from 0
must be < 1e-25 over >= 200 random rational jets, and exactly 0 on the planted rational jets.
A single mismatched digit anywhere is a FAIL of that target, reported, not tuned.

## 4. Controls, twins, failure rules

- **Control**: the record's own sympy self-check, `slp1_source_sympy_check.out`, rerun unmodified
  (`astra_63_push/radial.py`, `python3 -I`), must print its four lines and pass its own assertions.
- **Control**: this lane's `cd_sympy_check.py` recomputes the Ricci contraction, the identity and the planted
  jets independently of the Lean transcription; it must pass its own assertions.
- **Twin T1** (`twins/T1_gauge_fixed.lean`): the gauge-fixed density (R = r B, A = B, isotropic Ricci scalar,
  SRA1's `RsS`) presented as the unfixed chart density — claiming the general `RsU` equals the isotropic
  `RsS` at a planted jet with A != R/r. Must FAIL to compile (the claim is false there).
- **Twin T2** (`twins/T2_source_dropped.lean`): a restored term dropped silently — the claim that the
  gamma-restored first-order residual equals the gamma-free one at a jet with `gam*F'(0) != 0` and
  `phi1' + 2*phi1/r != 0`. Must FAIL to compile.
- **Control C-T1 / C-T2** (`twins/controls/`): each twin with its mutation undone must compile.
- **Failure rules**: a twin that compiles means the criteria are wrong (DEPARTURES). A Lean target that is
  false as frozen is reported REFUTED or STATEMENT FALSE with the counterexample, never silently weakened. A
  build that is not from source into an empty folder outside the repository is not a run of record.
- **Words**: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED /
  STATEMENT FALSE. Claim closure only for the scope established; a negative result is a deliverable.

## 5. Planted values (frozen, exact rationals)

De Sitter static jet, `Lam = 9/4`, r = 1 (`f = 1 - Lam r^2/3 = 1/4`, N = sqrt f, A = 1/sqrt f, R = r):
`n = 1/2, n1 = -3/2, n2 = -6, a = 2, a1 = 6, a2 = 60, rr = 1, r1 = 1, r2 = 0`
`RsU = 9 = 4*Lam`; `gravU = -5/2`; `fluxD = -19/4`; `gravU - fluxD = 9/4 = n*a*rr^2*(RsU/2 - Lam)`.

Flat jet, `Lam = 1`, r = 2, `N = A = 1`, `R = r`:
`n = 1, n1 = n2 = 0, a = 1, a1 = a2 = 0, rr = 2, r1 = 1, r2 = 0`
`RsU = 0`; `gravU = -2`; `fluxD = 2`; `gravU - fluxD = -4 = n*a*rr^2*(RsU/2 - Lam)`.

Generic jet G1 (rational, all slots distinct, `Lam = 1/2`, r = 3/2):
`n = 3/2, n1 = 1/2, n2 = -1/3, a = 5/2, a1 = -1/4, a2 = 2/7, rr = 7/4, r1 = 3/5, r2 = -2/9`.
`RsU` at G1: the exact rational printed by `cd_sympy_check.out` (frozen as a procedure: Lean literal must
equal the sympy rational digit for digit; the value is reported in REPORT.md with its script).

Planted gamma witness (§C18): at the jet `n = a = rr = 1, n1 = 1, a1 = -1/4, p = 3/5, p1 = -2/7` the value of
`dPi/da` is nonzero; the exact value is printed by the Lean theorem and by `cd_sympy_check.py`, and the two
must agree.

## 6. Build hygiene (from the shared brief)

- Build from source into an EMPTY folder outside the repository, record build folder off the search path,
  one Lean process at a time, `LEAN_NUM_THREADS=2`, pattern of
  `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` with REPO depth three levels (`LANE/../../..`).
- Standard axioms only `[propext, Classical.choice, Quot.sound]`; zero `sorry`/`admit`; a `#print axioms`
  audit over every theorem under `QW4CD`; source scan 0.
- SHA-256 anchors on every record source in the import closure, unchanged before/after.
- The run ends with the line `QW4_CHART_DENSITY BUILD OK` only if every check above holds.

## 7. Deliverables

`FROZEN_CRITERIA.md` (this file, alone first), `REPORT.md`, Lean (`QW4CD_*.lean`), scripts
(`cd_sympy_check.py`, `build_chart_density.py`), captured `.out` files,
`QW4_CHART_DENSITY_results.json`, `twins/` with controls, `DEPARTURES.md`, `SOURCES.md`. Scratch stays in
`_scratch/` and is not committed. Result commit on top, pathspec only.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
