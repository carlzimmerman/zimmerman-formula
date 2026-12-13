# QW5_R5_SLIP · REPORT — the second-order slip sector of (A)'s static spherical solution, and the frozen A1 data lines

Lane QW5_R5_SLIP, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, commit `dad5e1ecf4`, committed
ALONE before any script, number, Lean file or build output existed in the folder; it is not edited here (the
departures are `DEPARTURES.md`). Information only: **adopts nothing, changes no gate word.** kappa = 1/2, 5.41
and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2; every number is
printed per footing and no number of one footing enters a result of the other. No network; no fitting; no new
fields; no new coefficient.

## 1 · The word

**R5 INSUFFICIENT / NO-GO.
PROVED (scope: the record's own reduced static density `SLP1.Dbulk`/`SLP1.Erad`, isotropic gauge R = rA, clock
tau = t, P eliminated at the Legendre value, lambda = 0, gam = 0, dust baryons): the record's radial equation
fixes the slip derivative ALGEBRAICALLY, at every order in the eps-expansion — the second-order sector adds NO
independent radial degree of freedom and NO second integration constant that survives every constraint; and its
non-Lambda part is negative, so the slip sector cannot add lensing mass at all.
PROVED MODULO the named step `closed_form_link` (below): the eps^2 coefficients E2, EN2 used in the structural
lemmas are the exact computer-algebra coefficients of `SLP1.Erad`/`SLP1.Dbulk` (sympy literal, K3-K7, K11).**

There is no scope in which R5 carries the frozen missing mass. The decisive fact is not a small number, it is a
sign: the record's own radial equation reads, exactly,

    1 - Q^2 = Lambda R^2 - mu^2 R^2 (1/N-1)^2 - 2 a0^2 R^2 rho(u)  -  S_src ,
    Q = (R N)'/(A N),   rho(u) = u/(1+u) - log(1+u) + u^2/2 >= 0,   u = |N'|/(a0 N A),

and with the exact identity `1 - Q = r S'` (isotropic gauge) the slip is

    S'(r) = [ Lambda R^2 - mu^2 R^2 (1/N-1)^2 - 2 a0^2 R^2 rho(u) - S_src ] / ( r (1+Q) ).

Every term but the Lambda term is non-positive in the residual. So **S' <= Lambda R^2/(r(1+Q))**, and the Lambda
term is exactly the de Sitter background slip that QW4_LENSING_HALF proves cancels in DeltaSigma (same-Lambda
background subtraction, "Lambda column 0.614 kg/m^2 gives DeltaSigma = 0 identically"). The physical (non-Lambda)
slip is <= 0 at every radius of every configuration in the class: **the slip sector can only REMOVE lensing mass.**

## 2 · What was asked, and the two routes used

Frozen question (FROZEN_CRITERIA.md §1): extend the static spherical eps-expansion of (A)'s own reduced density to
second order with a slip coefficient sigma, derive the second-order field equations exactly, decide whether the
second-order sector adds an independent radial degree of freedom / second integration constant that survives every
constraint, and test it against A1's three frozen data lines.

Two independent routes, both run:

- **the exact route** (no expansion): the closed form of the record's radial residual (§3), which is an identity
  in the record's own slots and therefore holds at every order and non-perturbatively. This is the route that
  decides the numbers.
- **the eps-expansion route** (the frozen task's literal request): the eps^1 and eps^2 coefficients of the three
  slot residuals, derived exactly in `qw5_slip_derive.py` (K3-K7, K11) and closed in Lean (`QW5R5.lean`, T1-T12).
  This is the route that settles the integration-constant question.

## 3 · Result 1 — the exact closed form of the radial equation (PROVED, scope)

`qw5_slip_derive.py` K1, Lean `QW5R5.erad_closed` (T1): with `Q = (R' + R N'/N)/A = (R N)'/(A N)` and
`u = |N'|/(a0 N A)`,

    Erad = 1 - Q^2 - Lambda R^2 + mu^2 R^2 (1/N-1)^2 + 2 a0^2 R^2 rho(u),      rho(u) = u/(1+u) - log(1+u) + u^2/2,

**literal zero residual** (sympy `simplify(expand(lhs-rhs)) = 0`, both absolute-value branches; Lean T1 by
`field_simp`/`ring` with `sq_abs`). Note what the identity does to the law sector: the density's `a0` term is
`2 a0^2 (u - log(1+u))` (SRA1's `legH`), and its A-slot derivative produces `2 a0^2 (u/(1+u) - log(1+u))`; the
`-a0^2 u^2` part of that is exactly the square that completes the gravity terms into `-Q^2`, and the exact
remainder is `rho(u) >= 0`.

`rho` lemmas (K2; Lean T2-T4): `rho(0) = 0`, `rho'(u) = u^2 (2+u)/(1+u)^2 >= 0`, hence `rho(u) >= 0` for
`u >= 0` (Lean `rho_nonneg` via `monotoneOn_of_deriv_nonneg`), and `rho = (2/3)u^3 - (3/4)u^4 + O(u^5)` — a
**cubic** zero at u = 0, not a quadratic one.

Exact slip identity (K10a, K10b; Lean T5): with `R = r A` (the record's isotropic gauge),
`Q = 1 + r (Phi'/(1+Phi) - Psi'/(1-Psi))`, so `1 - Q = r S'` with `S' := Psi'/(1-Psi) - Phi'/(1+Phi)`, and
`1 - Q^2 = r S' (1+Q)`.

Exact slip law and sign bound (K10c; Lean T6 `slip_le_dSitter`): the equation above gives
`S' = [Lambda R^2 - mu^2 R^2 (1/N-1)^2 - 2 a0^2 R^2 rho(u) - S_src]/(r(1+Q))`, and since `rho >= 0` and
`(1/N-1)^2 >= 0`, `S' <= Lambda R^2/(r(1+Q))`, with equality iff `N = 1`, `rho(u) = 0` and `S_src = 0` (the de
Sitter configuration). **This is the first kill** (FROZEN_CRITERIA §3, b3), and it fires before any number.

## 4 · Result 2 — the second-order sector adds no independent radial degree of freedom (PROVED, scope)

The eps-expansion. Family: `N = 1 + e Phi1 + e^2 Phi2`, `A = 1 - e Psi1 - e^2 Psi2`, `R = r(1 - e Psi1 - e^2 Psi2)`,
`Lambda -> e Lambda`, fixed potentials, fixed a0 (the record's own scaling).

- **eps^0**: zero in all three slots (K3b, `E0 = 0`; EN0 = ER0 = 0).
- **eps^1**: the A slot is exactly SLP1's `E1 = 2 r (Psi1' - Phi1') - Lambda r^2` (K3c; identical to SLP1's own
  `E1`, and the N slot is `EN1 = -Lambda r^2 + 2 mu^2 r^2 Phi1 - 4 r Phi1' - 2 r^2 Phi1'' + 2 r^2 Psi1'' + 4 r Psi1'`,
  identical to QW4_SLIP_LIFT's printed `EN1`; both cross-checked numerically against finite differences of the
  exact density, K12: ratios `1.0021 / 1.0057` at e = 1/100 and `1.0011 / 1.0028` at e = 1/200, i.e. the numeric
  residual is `e * R1 + O(e^2)`).
- **eps^2**: the A-slot coefficient is, exactly (K4),

      E2 = 2 r (Psi2' - Phi2') + [ 2 Lambda r^2 Psi1 + mu^2 r^2 Phi1^2 - r^2 (Psi1' - Phi1')^2 + r (Phi1^2 + Psi1^2)' ]

  with three structural facts, each exact: `dE2/dPhi2 = dE2/dPsi2 = 0`, `dE2/dPhi2' = -2r`, `dE2/dPsi2' = +2r`
  (K4a, K4b; Lean T7 `E2_slip_form`, T8 `E2_slip_only`). So **E2 depends on the second-order fields only through
  S2' = Psi2' - Phi2', with coefficient exactly 2r != 0**: the second-order radial equation fixes S2' algebraically
  from the first-order solution. Its only homogeneous mode is a constant in `S2 = Psi2 - Phi2` (Lean T9
  `E2_determined`: two configurations with the same first-order data and E2 = 0 have equal S2').

- **The constant mode is not free.** The mode `(Phi2, Psi2) -> (Phi2 + K, Psi2 + K)` leaves the A slot untouched
  (K5b, EA2(mode) = 0) and the R slot untouched (K5d, ER2(mode) = 0), but the N slot sees it with coefficient
  `2 mu^2 r^2 K != 0` (K5c, exact on the pure-mode family `N = 1 + e^2 K`, `A = R/r = 1 - e^2 K`, where `N' = 0`
  and `u = 0`; Lean T10 `N_const_mode_ne`). Note this is the mass term, not a derivative: it cannot be removed by
  choosing a gauge, and it is not a boundary condition. So the constant mode is *determined*, not free.

**Answer to the frozen sub-question (Q1, Q2).** The second-order sector adds ONE integration constant in the slip
sector — the constant part of `S2 = Psi2 - Phi2` — and it is killed: it does not enter `S'` (so it carries no
lensing mass and no dynamical mass), it is the constant part of both potentials (removed by the record's
normalisation `N, A -> 1` at infinity), and the N slot's mass term fixes it. No second integration constant
survives every constraint. SLP1's first-order `c` does not re-enter as a free parameter: on TPS1's family
`S1' = Lambda r/2 + c/r^2` the first-order residual is exactly `2c/r` (K6, Lean T11 `E1_slip_constant`,
`E1_c_eq_zero`), so `c = 0` is forced pointwise at order e, and at order e^2 the slip is the fixed functional of
the first-order solution above. The formal E2 does depend on c (`dE2/dc = (-Lambda r^3 - 2 c + 2 Psi1 r)/r^2`,
K6), which is precisely why a nonzero c cannot be smuggled to second order: it would already have failed at
order e.

**The literal "Psi = sigma Phi" (constant sigma).** On `Psi1 = sigma Phi1` with constant sigma, `E1 = 0` gives
`Phi1' = Lambda r/(2(sigma-1))` while the source-free N slot gives `2 mu^2 r^2 Phi1 + 2 Lambda r^2 = 0`, i.e.
`Phi1 = -Lambda/mu^2` (a constant, so `Phi1' = 0`), and then `E1 = -Lambda r^2 != 0` (K11; Lean T12
`sigma_branch_false`). So the constant-sigma parametrisation has **no** first-order solution for `Lambda != 0`;
the admissible family is TPS1's derivative form `S1' = Lambda r/2` (sigma is not a constant, which is the
"equivalent parametrisation" the frozen criteria allowed). This is a finding in its own right: the slip is not a
fixed multiple of the potential in (A)'s grammar.

## 5 · Result 3 — the sources at second order (exact)

- **Baryon fluid stress** (CHART_DENSITY form, expanded exactly; K8). With `m = M/(A R^2)` and `p_b = m rho_b'(m)
  - rho_b(m)`, the A slot is `n * 2 K R^2 p_b`. On the family `m = M/(r^2 (1 - e Psi)^3)`, so
  `p_b = 6 M^2 Psi1 (3 M rho_b''' + r^2 rho_b'')/r^6` at first order and
  `3 M^2 (30 M Psi1^2 rho_b''' + 6 M Psi2 rho_b''' + 7 Psi1^2 r^2 rho_b'' + 2 Psi2 r^2 rho_b'')/r^6` at second order
  (K8, printed). **For the record's dust baryons (`rho_b(m) = m`) p_b = 0 identically at every order** (K8a;
  CHART_DENSITY's `dust_src`, `dust_pressure`), so the record's own second-order fluid stress is zero.
- **The pressure a slip would need.** Solving the exact slip law for a source that alone supplies the frozen
  required slip gives `p_b = -0.58 rho_b` (SLACS, canonical; -0.53 alt), `-0.49` (X-COP; -0.39 alt), `-0.36`
  (G13a M3; -0.23 alt) — a **tension of the order of the rest-mass density**, i.e. `p_b/(rho_b c^2) = -0.23 ..
  -0.58`. No slot of (A) provides a negative pressure of that order; the record's baryons provide exactly zero.
- **Layer stress**: enters the radial equation only through its radial part `2 K R^2 p_r` (CHART_DENSITY
  `layer_A_radial`, `layer_tang_A`), so it is the same channel as `p_b` and inherits the same bound.
- **Gamma term**: `-2 r^2 gam F'(0)(Phi'' + 2 Phi'/r)` at first order (CHART_DENSITY `E1src`), first order in
  gam, and gam = 0 is the record's static-sector postulate P14; restoring it is a departure, not a mechanism of
  (A) (`DEPARTURES.md` D6).
- **The a0 law sector does not enter the A slot at order e^2** (K7: the law term's eps^2 coefficient is exactly
  zero, because `rho` has a cubic zero at u = 0). So the law cannot source the second-order slip in the Newtonian
  regime; at the anchors, where `u = g/a0` is 0.1 to 40, the expansion is not uniform (H8) and the exact route
  of §3 is the one that decides.

## 6 · Result 4 — the numbers at the frozen anchors

Inputs: MMR1's committed `mmr1_main.json` (points; per-point `R`, `Mb`, `r`), A1's medians as the frozen
comparison numbers (SLACS 1.88e11 Msun at R_E, X-COP 5.07e13 at R500, G13a OUT-M3 2.27e13 at 2 Mpc), the
record's `a0` per footing and the derived `Lambda` per footing:
`Lambda_can = 1.090427e-52 /m^2`, `Lambda_alt = 1.592560e-52 /m^2`; `mu = 198/Mpc = 6.416743e-21 /m`.

`S'_req = 2 G M_req/r^2`; `S'` is the exact law of §3 (`Q = 1` to the accuracy that matters: the correction is
`O(Phi)`). All rows are medians over the anchor's own points, printed per footing by `qw5_slip_numbers.py`.

| anchor | footing | S'_req [/m] | S'_Lambda | S'_clock | S'_law | S'/S'_req | S'_Lambda/S'_req | S'_nonLambda/S'_req |
|---|---|---|---|---|---|---|---|---|
| SLACS R_E | canonical | 3.696e-26 | 6.847e-33 | -6.641e-32 | -9.938e-32 | **-5.034e-06** | 1.663e-07 | **-5.210e-06** |
| SLACS R_E | alt | 3.355e-26 | 1.000e-32 | -6.081e-32 | -9.179e-32 | **-4.943e-06** | 2.608e-07 | **-5.274e-06** |
| X-COP R500 | canonical | 1.078e-28 | 2.074e-30 | -2.202e-29 | -6.011e-35 | **-1.881e-01** | 1.877e-02 | **-2.080e-01** |
| X-COP R500 | alt | 8.618e-29 | 3.028e-30 | -1.871e-29 | -4.023e-35 | **-1.821e-01** | 3.422e-02 | **-2.184e-01** |
| G13a OUT-M3 | canonical | 1.761e-29 | 3.365e-30 | -2.902e-30 | -5.653e-37 | **+2.626e-02** | 1.911e-01 | **-1.648e-01** |
| G13a OUT-M3 | alt | 1.351e-29 | 4.914e-30 | -2.435e-30 | -3.617e-37 | **+1.834e-01** | 3.636e-01 | **-1.802e-01** |

Mass form: the slip delivers `M_del = r^2 S'/(2G)` = **-8.70e5 Msun** (SLACS, canonical; -8.10e5 alt),
**-9.52e12** (X-COP; -7.49e12 alt), **+5.96e11** (G13a M3; +3.20e12 alt) against the frozen
**1.88e11 / 5.07e13 / 2.27e13 Msun**. The G13a sign is the Lambda part alone (and it is the cancelled de Sitter
background); the physical part is negative at every anchor.

Readings, in order of strength:

1. **Sign** (b3, the first kill): `S'_nonLambda/S'_req` is negative at all three anchors on both footings:
   `-5.2e-6 .. -2.2e-1`. The slip sector cannot add a single solar mass of lensing excess; it subtracts.
2. **Magnitude** (b2 as frozen — *does not* hold, reported honestly): `S'/S'_req <= 1e-2` at all three anchors
   is **False**, because the Lambda column alone reaches `1.9e-1` (G13a M3, canonical) and `3.6e-1` (alt). But
   that column is the de Sitter background slip and cancels in DeltaSigma (LENSING_HALF); and even if one
   refused the cancellation, the total never reaches 1 at any anchor on either footing (max 0.1834).
3. **The second-order (perturbative) magnitude**, as an independent cross-check: on the record's own first-order
   vacuum solution (`Phi1 = -Lambda/mu^2`, `Psi1 = Phi1 + Lambda r^2/4`), the formal second-order slip is
   `S2' = -[3 Lambda r^2 Psi1 + mu^2 r^2 Phi1^2 - Lambda^2 r^4/4]/(2r)`, giving
   `S2'/S'_req = +8.2e-19 / -1.5e-9 / -4.0e-8` (SLACS / X-COP / G13a, canonical; `+1.9e-18 / -4.0e-9 / -1.1e-7`
   alt). The parametric bound agrees:
   a second-order mechanism needs a potential depth `Phi_need = sqrt((R-1) Phi_b)` = **1.4e-3 .. 1.5e-3**
   against the actual `Phi` = 1.4e-6 .. 5.3e-6, i.e. **260-490 times the measured depth**, so it can carry
   `(Phi/Phi_need)^2 = 4.2e-6 .. 1.5e-5` of the frozen mass at most (printed per anchor per footing).
4. **Pressure channel**: the required tension is `-0.23 .. -0.58 rho_b` in mass units (see §5), which no slot of
   (A) provides.

## 7 · Checks, measured against the frozen thresholds

| check | verdict | measured | threshold | source |
|---|---|---|---|---|
| K1 exact closed form | **PASS** | residual 0, both branches | literal 0 | `qw5_slip_derive.out` |
| K2 rho sign and cubic zero | **PASS** | rho' = u^2(2+u)/(1+u)^2 >= 0; rho = (2/3)u^3 - (3/4)u^4 | exact | `qw5_slip_derive.out`, Lean T2-T4 |
| K3-K4 E1 and E2 | **PASS** | E1 = SLP1.E1; E2 = 2r S2' + src; d/dPhi2' = -2r, d/dPsi2' = +2r | exact | `qw5_slip_derive.out`, Lean T7-T9 |
| K5 constant mode | **PASS** | A slot 0; N slot 2 mu^2 r^2 K; R slot 0 | exact | `qw5_slip_derive.out`, Lean T10 |
| K6 c re-entry | **PASS** | E1 = 2c/r on the TPS1 family; dE2/dc printed | exact | `qw5_slip_derive.out`, Lean T11 |
| K7 a0 sector at e^2 | **PASS** | coefficient exactly 0 | exact | `qw5_slip_derive.out` |
| K11 constant sigma | **PASS** | no first-order solution for Lambda != 0 | exact | `qw5_slip_derive.out`, Lean T12 |
| K12 numeric cross-check | **PASS** | ratios 1.0021/1.0057 (e=1/100) -> 1.0011/1.0028 (e=1/200) | residual = e R1 + O(e^2) | `qw5_slip_derive.out` |
| (a) CARRIES MASS | **FAIL** (mechanism) | max total ratio 0.1834 < 1; non-Lambda negative everywhere | ratio >= 1 at one anchor | `qw5_slip_numbers.out` |
| (b1) structural no-constant | **PASS** | E2 = 2r S2' + src; sole homogeneous mode killed by 2 mu^2 r^2 | exact | §4, Lean T7-T10 |
| (b2) magnitude <= 1e-2 | **FAIL** (for the total; the non-Lambda column passes) | total up to 0.1834 at G13a alt | <= 1e-2 | `qw5_slip_numbers.out` |
| (b3) sign | **PASS** | non-Lambda ratio negative at 3/3 anchors, 2/2 footings | all negative | `qw5_slip_numbers.out` |
| planted numeric control | **PASS** | slip = S_req gives ratio 1.0; zero slip gives 0.0 | readable PASS and FAIL | `qw5_slip_numbers.out` |
| twins | **PASS** | 4/4 fail on content | every twin fails | `qw5r5_twins.out` |
| controls | **PASS** | 4/4 compile | every control compiles | `qw5r5_twins.out` |
| Lean build | **PASS** | see §9 | as frozen | `qw5r5_build.out`, `qw5r5_axioms.out` |

**The first kill** is (b3): the sign bound of §3, which fires before any number and holds for every configuration
in the class. The magnitude checks then confirm it.

## 8 · Why this is not "the same as A1's other rows"

A1's R5 was OPEN with the note "the second-order slip is SLP1's named open step". This lane closes that step in
the only sense available: the second-order sector is *computable* and it is *fixed* — there is no free constant to
tune, and the fixed value is negative. The mechanism is not "small", it is sign-forbidden: `DeltaM_slip <=
DeltaM_dSitter`, and the de Sitter part is the background. Any future R5-shaped proposal must therefore break one
of the two exact facts — `rho(u) >= 0` (i.e. leave the record's interpolation W) or `R = rA` (i.e. leave the
isotropic gauge) — and either is a departure from (A), not an untried corner of it.

## 9 · The Lean certificate

`QW5R5.lean`, namespace `QW5R5`, imports `SLP1_Defs` (the record's module, unedited; the lane does not redefine
`SLP1.Erad`). **13 theorems**, all under the namespace, every one on exactly `[propext, Classical.choice,
Quot.sound]`, non-standard 0, no `sorryAx`; source scan 0 code lines of `sorry`/`admit`/`axiom`/`native_decide`/
`unsafe` (`qw5r5_axioms.out`, `qw5r5_build.out`). Twins 4/4 fail on content, controls 4/4 compile
(`qw5r5_twins.out`); 68 record sources unchanged by SHA-256 before and after (`qw5r5_anchors.out`). Run of
record: `build_qw5r5.py` into an EMPTY folder outside the repository, the record's lake build folder OFF
`LEAN_PATH`, LEAN_NUM_THREADS=2, nice -n 10, one Lean process at a time; the 68 record modules of the closure
compiled FROM SOURCE plus the lane module, each exit 0, no error, no `sorry` warning; Lean 4.34.0-rc2 (commit
6a10ac8c22be), Mathlib 85e3a25e006c; wall 266.81 s; **peak resident memory 6,532,644,864 bytes = 6.53 GB** (set
by the record's import closure, as in SLP1's 6.51 GB and QW4_SLIP_LIFT's 6.53 GB); run ends `QW5R5 BUILD OK`
(`qw5r5_build.out`, `qw5r5_run.out`).

What the Lean does NOT do: it does not reprove that the closed forms `E2cf` (T7-T9) and the constant-mode
coefficient `2 mu^2 r^2 K` (T10) and the sigma-branch N-slot form (T12) are the eps^2 coefficients of
`SLP1.Erad`/`SLP1.Dbulk` — that identification is exact computer algebra (K4-K7, K11) and is the lane's named
modulo (`closed_form_link`, DEPARTURES D2), the same pattern as QW4_SYMCRIT_P's `density_link`.

## 10 · Hypothesis set, limits

Actually used: (A)'s reduced density `SLP1.Dbulk`/`SLP1.Erad` (SHA pinned in `qw5r5_anchors.out`), isotropic gauge
`R = rA`, clock `tau = t`, P eliminated at the Legendre value, `lambda = 0` (SRA1 on shell), `gam = 0` (P14), dust
baryons (CHART_DENSITY `dust_src`), `N, A > 0` off the axis, the record's `a0` per footing and `Lambda` derived
from it, MKV1's `mu = 198/Mpc` as a benchmark. The numbers use MMR1's committed points and A1's medians. The
small-u expansion of `rho` is used ONLY for the formal eps^2 coefficient (H8); the numbers use the exact `rho`.

Not claimed: any statement about non-spherical or non-static configurations; any statement at `gam != 0`; the
distributional shell case of a layer stress (CHART_DENSITY O2); the N-slot baryon source term (the record's
`Dbulk` is source-free in the metric slots, so the N-slot source is not derived here); the second-order lensing
observable `DeltaSigma_2` (unnecessary — the first-order bound suffices); any gate word; any adoption.

## 11 · Open steps, named

1. **`closed_form_link` in Lean** (D2): the eps^2 coefficients `E2cf`, `EN2(mode) = 2 mu^2 r^2 K` and the
   sigma-branch `EN1` as derivatives of `SLP1.Dbulk` (four `HasDerivAt` chain-rule lemmas plus the Taylor
   coefficient). Everything except this identification is Lean-certified.
2. **The N-slot baryon source at second order**: `Dbulk` carries no baryon term; deriving the N-slot source form
   (the record's `-rho Phi` coupling) and its eps^2 coefficient would close the last slot this lane touched by
   citation only.
3. **A uniform expansion in `u`**: at the anchors `u = g/a0` runs 0.1 to 40, so the eps-expansion is not uniform
   there (H8). A resummed expansion (or the exact route alone, as used here) is the honest form for a future lane
   that wants a formal series at cluster radii.
4. **The gamma sector with `gam F'(0) != 0`** (CHART_DENSITY O4): would add a first-order source and shift `p*`;
   excluded by P14, but not proved impossible as a departure.
5. **A departure test**: the two exact facts this NO-GO rests on are `rho >= 0` (the record's W) and `R = rA`
   (isotropic gauge). A lane that wants to reopen R5 must state which one it breaks, as a labelled new assumption.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
