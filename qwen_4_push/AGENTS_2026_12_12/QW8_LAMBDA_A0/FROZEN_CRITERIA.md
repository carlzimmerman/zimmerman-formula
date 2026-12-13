# QW8_LAMBDA_A0 · FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_LAMBDA_A0`, pillar 30 of
`neon_suggestions/12_MISSING_SIX_PILLARS.md`. This file is the frozen question. It is
committed ALONE, pathspec-only, with a private `GIT_INDEX_FILE`, before the lane contains
any script, number, Lean file or build output. No threshold, target or word below may
move after this commit; every deviation is a DEPARTURES entry.

**Information only: this lane adopts nothing and changes no gate word.** kappa = 1/2, the
share 5.41 and L* are FITTED, never derived. Footings are never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, reported separately, never averaged,
never mixed. No network. No fabricated number: every number printed with its source file
and the exact hypothesis set it depends on; an honest NEGATIVE is a deliverable.

## The question, and the two claims it must settle

Pillar 30 asks whether a **single-scale de Sitter Born–Infeld / Unruh–Verlinde horizon
action** — one in which Lambda is the ONLY dimensionful vacuum scale — **forces**

    a0 = kappa * c * sqrt(G rho_Lambda)      with      kappa = 1/2,

and whether **S-matrix / EFT positivity (a2 > 0), subluminality (c_s^2 <= 1) and the
absence of caustics** in static spherical symmetry **select Form B**, h(u) = u - ln(1+u).

Two separable claims, frozen as Part A and Part B. Each gets its own word; the lane's
headline word is fixed by the rule in §6.

## Record objects (read-only; the ONLY inputs)

| object | where | what it is |
|---|---|---|
| the law | `AGENTS_2026_12_11/BRIEF.md` L75; `argon_push/AG4_law_from_action/IDEA.md` | `g_obs^2 - g_bar^2 = a0 g_bar`; `a0 = kappa c sqrt(G rho_Lambda)`, kappa = 1/2, FITTED |
| Form B | `AG4_law_from_action/IDEA.md` G2; `QW7D_K12_QSLOT/FROZEN_CRITERIA.md` L93-L97 | `gbar = g^2/(g+a0)`; carrier potential `W(p) = -|p| - ln(1-|p|)` = `h(-|p|)`, `W' = p/(1-|p|)`, `W'' = 1/(1-|p|)^2`, `|p| < 1` |
| h(u) | pillar 30 (`12_MISSING_SIX_PILLARS.md` L38); QW7D L93 | `h(u) = u - ln(1+u)`, `h'(u) = u/(1+u)` = the simple interpolating function |
| capacity family | `AG4_law_from_action/IDEA.md` G3 | `K W_rem'(u) = u^2/(a0 - n u)`, rest state `gbar = u^2/(a0 - n u)`; n = 1 canonical Form B, n = 2 the quadratic a0-line, a DIFFERENT theory (half capacity) |
| Kappa ledger | `neon_push/sources/closure_2026_11_12/KAP1_kappa_new_routes/FROZEN_CRITERIA.md` L29-L31, L15, L50 | closed-route line 1 (dS–Unruh `g_eff = sqrt(a^2+c^2H^2) - cH`, "Taylor 1/2", root `a0 = 2cH_Lambda`, "off by Z"); line 4 (dS surface gravity, ratio 1/Z); `T_lock`: `kappa = sqrt(2/(3pi)) = 0.4607`; `T_can`: kappa = 1/2 on rho_Lambda |
| dS–Unruh balance, published | `neon_push/sources/STANDING.md` L538-L542; `neon_push/sources/README.md` L336-L345 | Milgrom 1999 Eqs. 6-9 derives the exact law from the dS–Unruh balance and FIXES its coefficient at `a0 = 2cH_Lambda`; `mu_hat(x) = sqrt(1+(2x)^{-2}) - (2x)^{-1}` with Eq. 8 is identically `g_obs^2 = g_bar^2 + a0 g_bar` (sympy difference 0); re-derived by Pikhitsa 2010, Klinkhamer & Kopp 2011; "that prediction is 2Z = 11.58x the value in use" |
| reduced GH postulate | `STANDING.md` L227-L230 | `a0 = cH_Lambda/2pi = 8.6257e-11`, `kappa_DE = Z/4pi = 0.460659`, `2cH_Lambda/a0 = 4pi`, an EXTERNAL POSTULATE (A75: the classical action has no hbar or k_B; Unruh–DeWitt alone gives cH_Lambda, 16.7 sigma out) |
| Z | `deepseek_push/GF1_germ_flip/README.md` R1 | `Z = 2 sqrt(8 pi/3) = 5.788810036...`; `Z^2 = 32 pi/3`; the germ `a0 = c sqrt(G rho_L)/n`, `kappa = 1/n`, n = 2 committed; the tie remains an empirical closure; V4: a structural origin of n = 2 is OPEN |
| kappa = 1/2 as SIS closure | `deepseek_push/GF2_closure_half/README.md` | `sigma^2 = C/2 = v_flat^2/2` from the log branch + Poisson + stationarity, `kappa := sigma^2/v_flat^2 = 1/2` EXACTLY; border 3: the vacuum coupling (`a0 <-> rho_Lambda` normalisation) is OUT of scope |
| 32pi content | `neon_push/sources/kappa_closure/README.md` k01, k03, k05 | k01 K2: with Lambda explicit and free NO equation of the action relates a0 to Lambda (proven); k03: the one coefficient-free identification is `a0 = c^2/(2pi L_dS)`, kappa = 0.461, 8.5% from 1/2; k05 S1: every pi in "32pi" is Einstein's 8pi, the only convention-free content is `1/kappa^2 = 4`; k05 R2: none of the natural vacuum constructions gives 1/2, nearest 0.461; **kappa = 1/2 stays FITTED** |
| ARGON 01 | commit `03dd0463c` (message, read-only) | the dynamical-modulus route to kappa is CLOSED with a theorem; no local (eps, W) fixes; **kappa stays FITTED**; `16/3 = Z^2/2pi` recorded as a NON-CLAIM (numerology guard) |
| S24 | `QW5_STRONG_AUDIT/REPORT.md` claim table | `a0 = 1/2 c sqrt(G rho_Lambda) = c^2 sqrt(Lambda/32pi)`, **a postulate**; kappa FITTED |
| DBI stability is blind | `QW_MONKEY_LAB/T012_BETA_STABILITY.md`; `runs/t012_beta_stability.py` | `K(u) = -M^4 + beta M^4 [1 - sqrt(1-x^2)]`; ghost `K'' > 0` and gradient `c_s^2 = (1-x^2)/(3-x^2) > 0` hold for EVERY beta > 0, `|x| < 1`; beta = 1 is an INTERIOR point; stability does NOT select it |

Nothing else is an input. No new fitted constant, no new field, no numerology target.

## Part A — does the single-scale horizon action force kappa = 1/2?

**A1 (dimensional theorem; exact algebra).** Build the exponent matrix of the four
quantities `{G, rho_Lambda, c, a0}` in `(m, kg, s)` and compute its nullspace exactly
(sympy, rational). Frozen gate: the nullspace has dimension exactly 1 and its generator is
`c * sqrt(G rho_Lambda)` (exponents `G^{1/2} rho^{1/2} c^{1}`), i.e. **dimensionally
a0 = kappa c sqrt(G rho_Lambda) with kappa a pure number of the action**. A nullspace of
dimension > 1, or a generator with a different exponent vector, is a FINDING and kills
A-SCALING. The theorem proves the SCALING only; by construction it cannot produce the
number, and a twin that claims it does must fail (T-A1).

**A2 (the dS–Unruh functional; exact algebra).** Take the record's balance functional

    g_eff(a) = sqrt(a^2 + c^2 H_Lambda^2) - c H_Lambda,

  (i) its deep limit: `g_eff/g -> g/(2 c H_Lambda)` as `g/(cH_Lambda) -> 0`. The MOND
  deep-field normalisation is `mu(g/a0) -> g/a0`; matching gives **q := a0/(cH_Lambda) = 2
  EXACTLY**. (ii) Its induced interpolating function `mu_du(g) = g_eff(g)/g` must equal
  `mu_hat(y) = sqrt(1+(2y)^{-2}) - (2y)^{-1}` at `y = g/a0` with `a0 = 2cH_Lambda`:
  **exact symbolic residual 0** required. (iii) With that `mu`, the law must be
  **identically `g_obs^2 - g_bar^2 = a0 g_bar`** (the record's published identity):
  exact residual 0 required. (iv) The same `mu_hat` must be **identically** the n = 2
  capacity member's interpolating function (`nu_2(x) = sqrt(1+1/x)`, `x = gbar/a0`):
  exact residual 0 required. A non-zero residual at (ii)/(iii)/(iv) is a FINDING.

**A3 (the coefficient census; exact pure numbers).** With `kappa = q * Z/2` and
`Z = 2 sqrt(8 pi/3)` (exact conversion; `rho_Lambda = Lambda c^2/(8 pi G)`,
`H_Lambda^2 = 8 pi G rho_Lambda/3`), tabulate every single-scale construction named in
the record with its `q = a0/(cH_Lambda)` and its `kappa`:

| construction | q | kappa (exact) | source |
|---|---|---|---|
| energy matching in the Einstein 8pi convention, `a0^2/(8 pi G) = rho c^2/(8 pi)` | 1 | 1 | derived here from the identity `kappa^2 = 1` |
| `a0 = c sqrt(G rho)` | 1 | Z/2 = 2.894405018... | k05 R2 |
| Unruh–DeWitt alone, `a0 = cH_Lambda` | 1 | Z/2 | STANDING A75 |
| **dS–Unruh balance (Milgrom 1999), `a0 = 2cH_Lambda`** | **2** | **Z = 5.788810036...** | STANDING L538-L542 |
| reduced GH wavelength, `a0 = cH_Lambda/(2pi)` | 1/(2pi) | Z/(4pi) = 0.460659... | STANDING L227; k03 |
| the fitted value in use | 1/Z | 1/2 | S24; BRIEF L75 |

Frozen gates: (a) every entry's `kappa` equals its exact closed form to `1e-12`
relative; (b) the number of census entries equal to 1/2 is **0**, and that count is
printed; (c) the closest entry's exact relative distance from 1/2 is printed; (d) the
`q` required by kappa = 1/2 is `1/Z = 0.172746...`, and no census entry's `q` equals it.
Kill (=> A-COEFFICIENT NEGATIVE): (b) = 0.

**A4 (numerology guards; each must fire).**
  1. *The Taylor 1/2.* `g_eff = cH(sqrt(1+g^2/(c^2H^2)) - 1) = g^2/(2cH) + O(g^4)`: the
     `1/2` in the expansion is a Taylor coefficient, not kappa. Gate: the twin that reads
     kappa = 1/2 off that coefficient must be off by the exact factor `2Z = 11.5776...`
     from A2's coefficient; the ratio is printed and must not equal 1 (tolerance 1e-6).
  2. *The 32pi restatement.* Prove exactly that
     `a0 = kappa c sqrt(G rho)` `<=>` `Lambda l0^2 = 8 pi/kappa^2` `<=>`
     `a0^2/(8 pi G) = rho c^2/(8 pi kappa^{-2}...)`, in particular that
     `kappa = 1/2` `<=>` `Lambda l0^2 = 32 pi` `<=>` `a0^2/(8 piG) = rho_L c^2/(32 pi)`.
     All three forms must hold with exact residual 0, and the natural 8pi version must
     give kappa = 1 exactly. Gate: the twin that "derives" kappa = 1/2 by asserting the
     4 in `32 pi = 4 * 8 pi` is CIRCULAR (the 4 is kappa^{-2} = 4 restated); it must fail.
  3. *The 16/3 non-claim.* `Z^2/(2 pi) = 16/3` exactly. Recorded, printed, and **not
     used**: no derivation below may contain the number 16/3 or any ratio of it.
  4. `a0 = c^2 sqrt(Lambda/32 pi)` (S24) must be proved exactly equivalent to
     `a0 = 1/2 c sqrt(G rho_Lambda)` under `rho_Lambda = Lambda c^2/(8 pi G)`.

**A5 (record reproductions = controls).** `Z = 5.788810036466141` to `1e-12` relative
(`GF1`); `cH_Lambda/Z` against the canonical a0 `9.3603e-11` to `5e-3` relative;
`cH_Lambda/(2pi)` against the record's `8.6257e-11` to `5e-3` relative; both footings
separately (alt: `a0 = 1.1312e-10` is kappa = 1/2 on `rho_crit,0`, i.e. kappa = 0.6041 on
`rho_Lambda`, KAP1 L11). Inputs: `H0 = 67.4 km/s/Mpc`, `Omega_L = 0.685`, `G = 6.674e-11`,
`c = 299792458`, `rho_crit,0 = 8.533238720309458e-27` (`GF1` register). A failure to
reproduce is a FINDING; the target is not adjusted.

**Words, Part A (frozen).**
- **A-SCALING = DERIVED (scope)** iff A1 holds, with scope = "Lambda is the only
  dimensionful vacuum scale; the exponent theorem fixes the scaling, not the number".
- **A-COEFFICIENT = NEGATIVE** iff A3's gate (b) holds (no single-scale construction in
  the census gives kappa = 1/2) and A4's guards fire.
- **A-VALUE = POSTULATE** iff A-COEFFICIENT is NEGATIVE: kappa = 1/2 is then an inserted
  pure number (S24's word), and the single-scale action's own output is quoted (the
  balance's `kappa = Z`; the reduced-GH postulate's `kappa = Z/4pi`), both as RIVALS.
- The horizon-action family cannot be credited with a derivation of kappa = 1/2 unless
  some census entry's exact kappa equals 1/2. It does not (A3).

## Part B — does positivity / subluminality / no-caustics select Form B?

**B0 (the objects, and the two readings of a2, both frozen now).**
  - The interpolating law `gbar = g mu(g/a0)`; its potential `H_mu(y) = int_0^y mu(s) ds`;
    Form B: `mu = y/(1+y)` and `H = y - ln(1+y) = h(y)` exactly.
  - **Reading R1 (the pillar's own object): `a2_IL := H_mu''''(0)/24`**, the quartic
    coefficient of the interpolating law's potential (the natural "a2" slot of a scalar
    EFT normalised so the quadratic term is `y^2/2`). Note that the record's reduced
    potential is the same function at negative argument, `W(p) = h(-|p|)`, so its quartic
    coefficient is identical: `a2_IL` is well defined on the record's own `W`.
  - **Reading R2 (the action's field-space quartic): `a2_FS := W''''(0)/24` with the
    record's field variable `p = u/a0`, i.e. the family `W_n'(p) = p/(1 - n p)`.**
    R1 and R2 are different objects and are reported separately; neither is allowed to
    borrow the other's verdict. The true S-matrix `a2` of a *propagating* carrier is NOT
    defined by the record's static action (the carrier is non-propagating at gamma = 0
    and L* is fitted); that absence is itself a finding (B6).
  - Families tested (declared, all "smooth interpolating laws"):
    (F1) Form B, `mu = y/(1+y)`;
    (F2) the record's slow-tail kernel `mu = 1 - 1/sqrt(1+2x)` (KAP1 L18);
    (F3) the capacity family `n > 0`, `nu_n(x) = [sqrt(n^2x^2+4x) + (2-n)x]/(2x)`,
         `mu_n = 1/nu_n` inverted exactly (`n = 1` Form B, `n = 2` quadratic a0-line);
    (F4) the alpha-family `mu_alpha = y/(1+y^alpha)^{1/alpha}`, `alpha > 0` (`alpha = 2`
         is the standard kernel; integer alpha only for analytic expansions);
    (F5) the one-parameter deformation `W_eps(p) = W(p) + eps p^4/4` (the non-uniqueness
         witness).

**B1 (a2_IL > 0).** Compute `a2_IL` exactly (Rational / sympy) for every member of
F1-F5. Gates:
  (a) F1: `a2_IL > 0` exactly, value printed;
  (b) F2: value printed (sign is a finding either way);
  (c) F3: `a2_IL(n)` as an exact function of n; the exact positivity interval in n is
      printed; **declared hypothesis H1: Form B (n = 1) is interior and the quadratic
      a0-line (n = 2) is OUTSIDE** (i.e. `a2_IL(2) < 0`); if H1 fails the sign is
      reported as it is and the bracket claim is withdrawn;
  (d) F4: `a2_IL(alpha)` for the integer alpha in `{1, 2, 3, 4}`; H2: `alpha = 2`
      (standard) is negative;
  (e) F5: `a2_IL(eps) = a2_IL(0) + eps/4` exactly.
Kill: any F1/F2 member with `a2_IL <= 0` (the test would then not even admit the record's
own kernels — reported).

**B2 (a2_FS > 0, the action's field-space reading).** Same for the family
`W_n'(p) = p/(1-np)`; `a2_FS(n)` exact; the exact sign/interval printed; H3: it is
positive for every n > 0 (the reading is BLIND). If H3 fails, the interval is reported
and the verdict follows the numbers, not H3.

**B3 (subluminality).** The record's own second variation (`QW7D` V8)
`d^2F = int[k_u^2/(eta^2 u^2) + W'' k^2/u^2]` fixes the characteristic ratio
`c_s^2(p) = 1/(eta^2 W''(p))` (named premise, stated with the record's `eta` ladder
`{10, 100, 1000, 10000}` from `QW5_J_FORM` L63; `eta = 1` reported separately as the
saturating control). Gates: for every member and every `p` in its physical domain,
`0 < c_s^2(p) <= 1`; the minimum and maximum are printed per member; the `p` at which the
extremum occurs is printed. Kill: any member with `c_s^2 > 1` anywhere (it fails), or
`c_s^2 <= 0` (ghost; it fails).

**B4 (no caustics in static spherical symmetry).** Two gates.
  (a) *Exact theorem.* For the capacity family the static relation is
      `gbar(r) = G M_b/r^2 = u^2/(a0 - n u)`, so `u(gbar)` is the exact root. Prove
      `du/dgbar > 0` for every `gbar > 0` and every `n > 0` (squaring argument, exact
      residual printed). A fold (`du/dgbar = 0` at finite `gbar`) is a caustic; the gate
      requires its absence. Also prove `p = u/a0 -> 1/n` as `gbar -> infinity`, so the
      cap is `p = 1/n` and is approached strictly, never reached, at finite `gbar`.
  (b) *Numeric scan.* For the frozen grid `M_b in {1e10, 6.5e10, 1e11, 1e14} M_sun`,
      `r in {0.5, 1, 5, 10, 100} kpc`, `n in {1, 2, 3}`, both footings, print `gbar/a0`,
      `p_max`, the caustic margin `1 - n p_max`, and `dp_max/dlnM_b`. Kill: any
      `p_max >= 1/n` (a real caustic) or any non-monotone `u(gbar)`.
  This gate is required to be *blind* (all n pass); if it is not, the finding is reported
  and B-SELECTED is re-evaluated.

**B5 (uniqueness).** Gate U1: exhibit `theta_eps = W(p) + eps p^4/4` with an explicit
`eps != 0` (frozen values `eps = 1/100` and `eps = 1`) and show it passes B1-B4 with the
same `eta` ladder and the same caustic structure; the admissible `eps` interval is
computed exactly and printed. Gate U2: the structural statement — every condition in
B1-B4 is a STRICT inequality on finitely many derivatives at one point (plus a strict
positivity of a coefficient), hence its solution set is OPEN in the `C^4` jet at `p = 0`;
an open set is not a point; Form B is an interior point (verify its distance to each
boundary is strictly positive, with numbers). If U1 and U2 hold, Form B is NOT selected.
Kill (=> B-SELECTED): every `eps != 0` in the computed interval fails at least one test
(impossible if U2's argument is correct — then the criteria were wrong and DEPARTURES
says so).

**B6 (the cross-check the pillar never asked but needs).** Part A's balance law is the
n = 2 capacity member (A2.iv). Test that member against B1: if `a2_IL(n=2) < 0`, the two
pillar-30 mechanisms are mutually INCONSISTENT — the mechanism that derives the
Lambda->a0 coefficient produces the law that the positivity test excludes. That
inconsistency is reported as the lane's sharpest finding, with both exact numbers.

**Words, Part B (frozen).**
- **B-SELECTED** iff every tested family admits exactly one member on the strict side of
  every gate AND B5's witness fails.
- **B-BRACKETED** iff B1's (c)/(d) hold, i.e. a2 excludes at least one NAMED rival
  (the quadratic a0-line and/or the standard kernel) while Form B is interior; the exact
  interval is then quoted. A bracket is not a selection.
- **B-BLIND** iff every test is blind to the family parameter (all members pass).
- **B-NEGATIVE** iff Form B is not selected (B-SELECTED fails). B-BRACKETED and
  B-NEGATIVE can both hold, and the report must say so in one sentence.

## Twins and controls (frozen expectations)

| id | what it attacks | must |
|---|---|---|
| T-A1 | "dimensions give kappa = 1/2" | FAIL: the nullspace generator carries a free multiplicative pure number; inserting 1/2 is a postulate, not an output |
| T-A2 | kappa read off the Taylor coefficient of `g_eff` | FAIL: the exact balance coefficient is q = 2; the twin's 1/2 is off by `2Z = 11.5776...` |
| T-A3 | "kappa = 1/2 from `32 pi = 4 * 8 pi`" | FAIL: circular (the 4 is `kappa^{-2}` restated); the natural 8pi convention gives kappa = 1 |
| T-A4 | `mu_hat` with the sign of the `(2x)^{-1}` term flipped | FAIL: wrong deep limit; the law identity residual is not 0 |
| T-B1 | the n = 2 quadratic a0-line put through `a2_IL > 0` | FAIL: `a2_IL(n=2) < 0`, B1's kill fires |
| T-B2 | a superluminal member (`W'' < 1/eta^2` somewhere) | FAIL: `c_s^2 > 1` at the printed `p` |
| T-B3 | a member whose caustic sits INSIDE the physical domain (`p0 < 1/n`) | FAIL: `p_max >= p0`, B4's kill fires |
| T-B4 | "a2_FS selects Form B" | FAIL: `a2_FS(n) > 0` for every n, i.e. the reading is blind |
| C-A1 | `Z` against GF1's `5.788810036466141` | PASS to 1e-12 relative |
| C-A2 | `cH_Lambda/Z` against canonical a0 | PASS to 5e-3 relative |
| C-A3 | `cH_Lambda/(2pi)` against the record's `8.6257e-11` | PASS to 5e-3 relative |
| C-A4 | the Milgrom identity and the n = 2 identity, exact | PASS: residual 0 |
| C-B1 | Form B through B1-B4 | PASS: all gates, exact values printed |
| C-B2 | deep-MOND limit `nu sqrt(x) -> 1` for every family | PASS: the tests are not merely the deep limit |
| C-B3 | the record's `W' = p/(1-p)`, `W'' = 1/(1-p)^2` | PASS: exact symbolic residual 0 |

A twin that PASSES means these criteria were wrong: say so in DEPARTURES.md and in the
REPORT, prominently. A control that FAILS aborts the claim it controls.

## Files this lane will commit

`FROZEN_CRITERIA.md` (this file, alone first), `REPORT.md`, `DEPARTURES.md`,
`SOURCES.md`, `qw8_p1.py` + `qw8_p1.out`, `qw8_p2.py` + `qw8_p2.out`,
`qw8_twins.py` + `qw8_twins.out`, `QW8_LAMBDA_A0_results.json`, `twins/` and
`twins/controls/` (the mutation and control scripts). `_scratch/` holds the private
index and intermediate JSON and is untracked and never committed. Commits are
pathspec-only with a private `GIT_INDEX_FILE` seeded from `HEAD`;
`git diff --cached --name-status` before every commit; `index.lock` polled in a bounded
loop, never deleted; no absolute repo path in any committed output; every committed file
ends with the termination line.

## Words (frozen, once)

Lane words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) /
REFUTED / NOT EVALUATED / STATEMENT FALSE. This lane's words:
**A-SCALING DERIVED (scope)**, **A-COEFFICIENT NEGATIVE**, **A-VALUE POSTULATE**,
**B-SELECTED / B-BRACKETED / B-BLIND**, **B-NEGATIVE**, plus **INCONSISTENT** if B6
fires. The headline word is **NEGATIVE** iff A-COEFFICIENT is NEGATIVE and B-SELECTED
fails. Claim closure only for the scope actually established. A negative result is a
deliverable.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
