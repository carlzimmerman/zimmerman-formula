# QW8_LAMBDA_A0 — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_LAMBDA_A0`, pillar 30 of
`neon_suggestions/12_MISSING_SIX_PILLARS.md`. Criteria `FROZEN_CRITERIA.md`, committed
ALONE first (`a8ac14e752`, one file). Information only: **this lane adopts nothing and
changes no gate word.** kappa = 1/2, the share 5.41 and L* stay FITTED. Footings never
pooled; both printed separately.

## Word

- **A-SCALING = DERIVED (scope).** With Lambda the only dimensionful vacuum scale, the
  exponent nullspace over `{G, rho_Lambda, c, a0}` is one-dimensional and spanned by
  `c sqrt(G rho_Lambda)`. The SCALING is a dimensional theorem; the pure number is not.
- **A-COEFFICIENT = NEGATIVE.** No single-scale de Sitter / Unruh–Verlinde construction in
  the record's census gives kappa = 1/2. The record's own balance functional FIXES a
  coefficient — and it is **q = a0/(cH_Lambda) = 2**, i.e. **kappa = Z = 5.788810036**,
  which is `2Z = 11.5776` times the canonical a0. The nearest rival, the reduced
  Gibbons–Hawking postulate `a0 = cH_Lambda/(2 pi)`, gives kappa = 0.460659 (7.87 % below
  1/2).
- **A-VALUE = POSTULATE.** kappa = 1/2 is an inserted pure number (S24's own word:
  "a postulate; kappa FITTED"). The record's 1/2 has a different home: GF2's SIS closure
  coefficient, with GF1's one-integer bridge registered OPEN (V4).
- **B-NEGATIVE.** Positivity / subluminality / no-caustics do NOT select Form B.
- **B-BRACKETED (scope).** In the pillar's own reading of a2 (the quartic of the
  interpolating law), `a2 > 0` **excludes** the quadratic a0-line (a2 = -1/4) and the
  standard kernel (a2 = -1/8) and confines the capacity family to **n < (5 - sqrt5)/2 =
  1.381966011**, with Form B (n = 1) interior. A bracket, not a selection.
- **B-BLIND.** In the action's field-space reading of a2, and in the subluminality and
  no-caustic tests, every capacity member passes: those three tests are blind to n.
- **B6 INCONSISTENT.** Part A's mechanism produces the **n = 2** law, and Part B's a2
  criterion excludes **n = 2**. The pillar's two mechanisms contradict each other on the
  record's own objects.

**Headline: NEGATIVE on both pillar-30 claims.** The single-scale horizon action does not
force `a0 = 1/2 c sqrt(G rho_Lambda)`, and positivity does not select Form B. A negative
result is the deliverable.

## 1. What the pillar asked, and what the record already holds

Pillar 30 asks two things: (1) does a single-scale de Sitter Born–Infeld / Unruh–Verlinde
horizon action, with Lambda the only dimensionful vacuum scale, force
`a0 = kappa c sqrt(G rho_Lambda)` with kappa = 1/2; (2) do S-matrix / EFT positivity
(`a2 > 0`), subluminality (`c_s^2 <= 1`) and the absence of caustics select Form B,
`h(u) = u - ln(1+u)`?

The record already contains the exact objects for both. For (1): the closed route line
`KAP1` L29 ("`g_eff = sqrt(a^2 + c^2 H^2) - cH`, Taylor 1/2: forces the temperature root
`a0 = 2 c H_Lambda`, off by Z"), the published statement in `STANDING.md` L538-L543
(Milgrom 1999 derives the law from the dS–Unruh balance and fixes `a0 = 2cH_Lambda`;
"2Z = 11.58x the value in use"; the programme's contribution is a re-normalisation
`kappa = 1/2` **in place of** Milgrom's 2), and the coefficient census of `k05` R2. For
(2): `QW7D`'s `W(p) = -|p| - ln(1-|p|)`, `W' = p/(1-|p|)`, `W'' = 1/(1-|p|)^2` and its V8
second variation, AG4's capacity family n (n = 1 Form B, n = 2 the quadratic a0-line), and
`KAP1` L18's second kernel (the slow tail). The lane's job was to make these exact, not to
invent a new action.

## 2. Part A — the coefficient

### 2.1 A1: the scaling is a dimensional theorem; the number is not

The exponent matrix of `{G, rho, c, a0}` in `(m, kg, s)` has a **one-dimensional**
nullspace, generator `(1/2, 1/2, 1, -1)`, i.e.

    a0 = kappa * c * sqrt(G rho_Lambda),   kappa a pure number.

Gate A1 passes (`A1.nullspace_dim`, `A1.generator`). The theorem fixes the RAY, not the
point: the generator scaled by any number is still a solution, so nothing in the algebra
determines kappa (twin T-A1). This is the honest content of "Lambda is the only scale".

### 2.2 A2: the dS–Unruh balance fixes the coefficient — at 2, not 1/2

The record's balance functional is `g_eff(a) = sqrt(a^2 + c^2 H^2) - c H`. Its deep limit
is exact:

    g_eff = g^2/(2 c H) + O(g^4)     (`A2.deeplimit`)

The MOND deep-field normalisation is `mu(g/a0) -> g/a0`; matching gives

    q := a0/(c H_Lambda) = 2        EXACTLY,

and with that `a0` the induced interpolating function `mu_du(g) = g_eff(g)/g` is
**identically** Milgrom's

    mu_hat(y) = sqrt(1 + (2y)^{-2}) - (2y)^{-1},   y = g/a0     (`A2.muhat_identity`,
    exact residual 0)

and the law is **identically** `g_obs^2 - g_bar^2 = a0 g_bar` (`A2.law_identity`, exact
residual 0). Three further exact facts close the identification:

- the same `mu` is **identically** the **n = 2** capacity member
  `nu_2(x) = sqrt(1 + 1/x)` (`A2.n2_member`, residual 0; the exact square
  `1 + 4 nu_2 x^2 = (2x+1)^2` is `A2.n2_sqrt`);
- Form B is the **n = 1** member, `g^2 = gbar (g + a0)` (`A2.formB_is_n1`, residual 0);
- the two laws differ identically (`A2.forms_distinct`; AG4 T7 says they coincide only if
  `gbar u = 0`).

So the single-scale dS–Unruh mechanism **does** force a coefficient and a law form — and
they are `kappa = q Z/2 = Z = 5.788810036` and the **quadratic a0-line (n = 2)**, not
kappa = 1/2 and not Form B. This reproduces, exactly, the record's KAP1 line 1 ("off by
Z") and STANDING's "2Z = 11.58x the value in use".

### 2.3 A3: the coefficient census (exact)

`kappa = q Z/2` with `Z = 2 sqrt(8 pi/3)` (exact conversion; `rho = Lambda c^2/(8 pi G)`,
`H^2 = 8 pi G rho/3`). The five CONSTRUCTIONS (the fitted value is the reference row, not
a construction; DEPARTURES D1):

| construction | q | kappa (exact) | kappa | source |
|---|---|---|---|---|
| energy matching in the Einstein 8pi convention | 1 | Z/2 | 2.894405018 | derived here |
| `a0 = c sqrt(G rho)` | 1 | Z/2 | 2.894405018 | k05 R2 |
| Unruh–DeWitt alone (`a0 = cH`) | 1 | Z/2 | 2.894405018 | STANDING A75 |
| **dS–Unruh balance (Milgrom 1999, `a0 = 2cH`)** | **2** | **Z** | **5.788810036** | STANDING L538 |
| reduced GH (`a0 = cH/(2 pi)`) | 1/(2 pi) | Z/(4 pi) | 0.460658866 | STANDING L227; k03 |
| *reference: the fitted value* | 1/Z | 1/2 | 0.5 | S24; BRIEF L75 |

Gates: **construction entries equal to 1/2: 0** (`A3.count_half`); no entry has kappa = 1/2
(`A3.no_entry_half`); the closest entry is 7.868 % away (`A3.closest_rel_dist`); the q
required by 1/2 is `1/Z = 0.172747074736` (`A3.q_required_half`), which no construction
supplies. **A-COEFFICIENT = NEGATIVE.**

### 2.4 A4: the three numerology guards, each fired

1. **The Taylor 1/2 is not kappa.** `g_eff = g^2/(2cH) + ...` has a `1/2` in it, and that
   is exactly where the `2` in `a0 = 2cH` comes from — but the coefficient of the law is
   `q = 2`, and the ratio of the balance's kappa to 1/2 is `2Z = 11.577620073`
   (`A4.Taylor_ratio_2Z`). A twin that reads kappa = 1/2 off the Taylor coefficient is off
   by `2Z` (T-A2).
2. **The 32pi is the same postulate re-spelled.** Exactly,
   `a0 = kappa c sqrt(G rho) <=> Lambda l0^2 = 8 pi/kappa^2` (`A4.restatement_32pi`,
   residual 0), so `kappa = 1/2 <=> Lambda l0^2 = 32 pi` (`A4.half_iff_32pi`), and
   `a0^2/(8 pi G) = kappa^2 rho c^2/(8 pi)` (`A4.energy_form`, residual 0). The natural
   8pi matching gives `kappa = 1`, not 1/2: the `4` in `32 pi = 4 * 8 pi` **is** `kappa^-2`
   inserted (T-A3, CIRCULAR). This is k05 S1's "every pi in 32pi is Einstein's 8pi" made
   exact.
3. **The 16/3 non-claim.** `Z^2/(2 pi) = 16/3` exactly (`A4.16_3_nonclaim`), printed and
   used nowhere — ARGON 01's guard is respected.
4. S24's other spelling is exact: `1/2 c sqrt(G rho_Lambda) = c^2 sqrt(Lambda/32 pi)`
   (`A4.S24_spelling`, residual 0).

### 2.5 A5: reproductions, both footings

`Z = 5.7888100364661412749` (`A5.Z`), GF1's `5.788810036466141` to `4.7e-17`
(`A5.Z_repro`). With `H0 = 67.4 km/s/Mpc`, `Omega_L = 0.685`, `rho_crit0 =
8.533238720309458e-27`, `c`, `G`:

| quantity | canonical | alt |
|---|---|---|
| `cH_f` | 5.41970115501348813e-10 | 6.54832241398145264e-10 |
| `cH_f/Z` | 9.36237520470099802e-11 | 1.13120354144130218e-10 |
| record a0 | 9.3603e-11 (rel 2.22e-4) | 1.1312e-10 (rel 3.13e-6) |
| `kappa` on `rho_Lambda` implied by the fit | 0.499889173172 | 0.604120202015 |
| census `a0` at q = 1 / 2 / (1/2pi) | 5.4197e-10 / 1.08394e-9 / 8.62572e-11 | 6.5483e-10 / 1.30966e-9 / 1.04220e-10 |

`cH_Lambda/(2 pi) = 8.62572228901251124e-11` against the record's `8.6257e-11` to `2.6e-6`
(`A5.repro_reduced_GH`). `2cH_Lambda/a0_canonical = 11.5801868637` against `2Z =
11.577620073`, the 0.02 % being the record's a0 rounding (`A5.ratio_2Z`, `A5.ratio_2Z_exact`).

### 2.6 The two different 1/2's — the reconciliation this lane owes the record

| the 1/2 at issue | object | status in this lane |
|---|---|---|
| `kappa_vac = a0/(c sqrt(G rho_Lambda)) = 1/2` | the **vacuum tie** | **POSTULATE** (S24). The single-scale horizon action gives `Z = 5.7888`; the nearest coefficient-free construction gives `Z/4pi = 0.460659` |
| `sigma^2/v_flat^2 = 1/2` | the **SIS closure coefficient** | **DERIVED (GF2, scope: the log configuration)**: log branch + Poisson + stationarity gives `sigma^2 = C/2`, with 0 entries carrying 1/2 |
| `kappa_vac = sigma^2/v_flat^2` (i.e. `1/n`, n = 2) | the **GF1 one-integer bridge** | **OPEN**: GF1's V4 names "a structural origin of n = 2" as the open step; its premise ledger calls the tie an empirical closure |

So the record's own 1/2 is the **SIS closure coefficient**, and the **bridge** from it to
the vacuum coefficient is the registered open step — not the horizon action. Nothing in
Part A touches GF2's result; what Part A shows is that the horizon route cannot be the
bridge. This is why the termination line's "kappa = 1/2 FITTED" is correct and why this
lane changes no gate word.

## 3. Part B — Form B selection

### 3.1 The objects, and the two readings of a2 (both frozen before the run)

`a2` is not one object. The criteria froze two readings, reported separately:

- **R1, the pillar's own object**: `a2_IL :=` the coefficient of `y^4` in the
  interpolating law's potential `H_mu(y) = int_0^y mu(s) ds`, normalised so the quadratic
  term is `y^2/2`. Form B: `H = y - ln(1+y) = h(y)`. (The record's `W(p) = h(-|p|)` is the
  same function at negative argument, so its quartic is identical.)
- **R2, the action's field-space quartic**: `a2_FS :=` the coefficient of `p^4` in the
  record's reduced potential `W_n(p)`, `p = u/a0`, i.e. the family `W_n'(p) = p/(1 - n p)`.
- **What is NOT defined**: the true S-matrix `a2` of a *propagating* carrier. The record's
  static action has no time-kinetic term for the carrier, the carrier is non-propagating at
  gamma = 0, and `L*` is fitted. That absence is a finding, not a gap this lane can fill
  (OPEN, §8).

### 3.2 B1: the interpolating-law quartic (exact)

| family | member | `a2_IL` |
|---|---|---|
| F1 Form B | `mu = y/(1+y)` | **+1/4** |
| F2 slow tail (the record's second kernel) | `mu = 1 - 1/sqrt(1+2x)` | **+5/8** |
| F3 capacity | `mu_n`, `nu_n = [sqrt(n^2x^2+4x)+(2-n)x]/(2x)` | **(n^2 - 5n + 5)/4** |
| F3 at n = 1/2, 3/4, 1, 5/4, 3/2, 2, 3, 4 | — | 11/16, 29/64, **1/4**, 5/64, **-1/16**, **-1/4**, **-1/4**, 1/4 |
| F4 alpha | `mu = y(1+y^alpha)^(-1/alpha)` at alpha = 1, 2, 3, 4, 6 | **1/4, -1/8, 0, 0, 0** |
| F5 deformation | `H_eps = H + eps y^4/4` | `1/4 + eps/4` |

Exact gates: `a2_IL(n) = (n^2 - 5n + 5)/4` (residual 0); Form B is interior; **the
quadratic a0-line n = 2 is outside, a2 = -1/4** (H1 holds); the bracket is
**n < (5 - sqrt5)/2 = 1.381966011** or n > 3.618033989 (the second branch is outside the
physical range of the capacity reading but is printed). `H2` holds: the standard kernel
(alpha = 2) is negative at `-1/8`.

**The bracket's honest limit**: it excludes the two named rivals but it does NOT single out
Form B, because

- the record's **own second kernel** (the slow tail) also passes, at `+5/8` — positivity
  does not even distinguish the record's two published kernels;
- every alpha >= 3 passes with `a2 = 0` (not strict, so not "selected");
- the deformation ray `eps > -1` passes (§3.6).

### 3.3 B2: the field-space quartic is blind

`W_n(p) = -p/n - ln(1 - n p)/n^2` series-expands to `p^2/2 + n p^3/3 + n^2 p^4/4 + ...`, so

    a2_FS(n) = n^2/4 > 0   for EVERY n > 0        (`B2.H3`, residual 0)

(1/4, 1, 9/4 at n = 1, 2, 3). `W_n` at n = 1 is exactly the record's `W(p)` (`B2.record_W`).
The reading is completely blind: twin T-B4 ("a2_FS selects Form B") is detected as false.
The two readings therefore disagree on the rivals — R1 excludes n = 2, R2 admits it — and
the report refuses to let one borrow the other's verdict.

### 3.4 B3: subluminality is blind

From the record's own V8 quadratic form `d^2F = int[k_u^2/(eta^2 u^2) + W'' k^2/u^2]` the
characteristic ratio is `c_s^2(p) = 1/(eta^2 W''(p))` (named premise, DEPARTURES D5). For
the capacity family `W'' = 1/(1 - n p)^2`, so

    c_s^2 = (1 - n p)^2 / eta^2,

which for every n and every `p` strictly inside the domain `p < 1/n` satisfies
`0 < c_s^2 <= 1/eta^2 <= 1` with the record's eta ladder `{10, 100, 1000, 10000}`
(max `0.01, 1e-4, 1e-6, 1e-8` for every n; `B3.n{1,2,3}_eta*` all pass). At `eta = 1` the
bound is saturated at `p = 0` (`c_s^2 = 1`), not violated. The gate is blind; its teeth are
shown by twin T-B2 (a potential with `W''` dipping below `1/eta^2` gives `c_s^2` up to
`1e10`).

### 3.5 B4: no caustics — an exact theorem, and a scan

The static relation is `gbar = G M_b/r^2 = u^2/(a0 - n u)`; the root is explicit. Then

    du/dgbar = [-n + (n^2 gbar + 2 a0)/sqrt(n^2 gbar^2 + 4 a0 gbar)]/2,

and the squared comparison is **exactly `4 a0^2 > 0`**
(`(n^2 gbar + 2a0)^2 - n^2(n^2 gbar^2 + 4 a0 gbar) = 4 a0^2`, `B4.fold_free`). Hence
`du/dgbar > 0` for every `gbar > 0` and every `n > 0`: **no fold, no caustic at finite
gbar, for any member of the family.** And `p -> 1/n` as `gbar -> infinity`
(`B4.cap_limit`): the cap is approached strictly and never reached.

The frozen scan (120 points: 4 masses x 5 radii x 3 n x 2 footings) confirms it: no margin
`1 - n p` is <= 0. The record's canonical galaxy (`M_b = 6.5e10 Msun`, `r = 1 kpc`,
`gbar/a0 = 96.81129181`) gives `p = 0.989878662` (n = 1), `0.498715454` (n = 2),
`0.332951640` (n = 3), margins `0.0101 / 0.00257 / 0.00115`; the alt footing gives
`gbar/a0 = 80.10809183` and `p = 0.987819125 / 0.498449272 / 0.332872273`. The worst margin
on the whole grid is `1.865025e-7` (canonical, `1e14 Msun`, `0.5 kpc`, n = 3,
`gbar/a0 = 595761.7958`) — small, positive, and reported. The gate is blind; its teeth are
shown by twin T-B3 (`W'' = p0 - p` has an interior zero at `p0 = 1/2`, reached at the finite
`gbar = 1/8`).

### 3.6 B5: uniqueness fails — an explicit ray of witnesses

Take `H_eps = h(y) + eps y^4/4` (equivalently `W_eps(p) = W(p) + eps p^4/4`; the same
function at `-p`). Then

- `a2_IL(eps) = 1/4 + eps/4` exactly, so `a2 > 0 <=> eps > -1`;
- `W_eps'' = 1/(1-p)^2 + 3 eps p^2 >= 1` for every `eps >= 0`, so `c_s^2 <= 1/eta^2 < 1`;
- the only branch point remains the log at `p = 1`: no new caustic.

So the admissible set contains the whole ray `eps in (-1, infinity)` — infinitely many
functions, all of them physically distinct laws (the deep and Newtonian limits are shared,
the transition differs at `O(p^3)` in `mu`). The two frozen witnesses `eps = 1/100` and
`eps = 1` pass every gate (`B5.witness_eps0.01`, `B5.witness_eps1.0`), and the interval's
boundary is exactly `eps = -1` (`B5.eps_at_minus1`, `B5.eps_interval`). Form B is an
interior point, with distances `1/4` (to `a2 = 0`), `0.99` (to `c_s^2 = 1` at eta = 10) and
`1.87e-7` (the smallest caustic margin on the frozen grid). All the conditions are strict
inequalities on a finite jet: their solution set is open, and an open set is not a point.
**B-SELECTED fails; B-NEGATIVE holds.**

### 3.7 B6: the two pillar-30 mechanisms contradict each other

Part A's balance produces the **n = 2** law exactly. Part B's a2 criterion gives
`a2_IL(n = 2) = -1/4 < 0`. Therefore, **read through the pillar's own two tests**, the
mechanism that fixes the Lambda -> a0 coefficient produces the law that the positivity test
excludes (`B6.consistency`). This is the lane's sharpest finding. Its scope is exact: it is
a contradiction between the pillar's own criteria on the record's own objects — not a
statement about nature, and not a claim that the n = 2 law is unphysical.

## 4. What this means for pillar 30, in one paragraph

Pillar 30 hoped the single-scale action would close two gaps at once. On the record's own
objects it closes neither: the dS–Unruh balance fixes a coefficient (`kappa = Z = 5.7888`)
and a law form (n = 2) that are both wrong for the programme; and the positivity cluster,
read on the interpolating law, fences off the n = 2 law (and the standard kernel) but
leaves an open cone of survivors that includes the record's own slow-tail kernel, the whole
`alpha >= 3` family and an infinite `eps` ray — Form B sits strictly inside, not at a
corner. The value kappa = 1/2 remains what the termination line says it is: FITTED, i.e.
here a POSTULATE whose record home is GF2's SIS closure plus GF1's open one-integer bridge.
Form B remains what AG4 made it: the **rest state of the frozen S2 action** — an
EQUALITY (a variational stationarity theorem), not an inequality. Positivity is the wrong
kind of instrument to select a point, and on this action it does not.

## 5. Twins and controls

`qw8_twins.out`: **TWINS 8/8 DETECTED; CONTROLS 7/7 PASS.** The twins are T-A1 (dimensions
give kappa), T-A2 (Taylor 1/2), T-A3 (32pi = 4·8pi, circular), T-A4 (sign-flipped
`mu_hat`), T-B1 (n = 2 through a2), T-B2 (superluminal member), T-B3 (interior caustic),
T-B4 (a2_FS selects Form B). The controls are C-A1..C-A3 (Z, canonical a0, reduced-GH a0),
C-A4 (both law identities exact), C-B1 (Form B through all gates), C-B2 (deep limits),
C-B3 (`W'`, `W''` exact). Each control reproduces a record number or an exact identity; no
twin passed.

## 6. Scope: what is NOT claimed

- Not claimed: that kappa = 1/2 is wrong. It is FITTED and this lane leaves it FITTED.
- Not claimed: that the n = 2 law is unphysical. Only that the pillar's own a2 criterion
  (R1 reading) excludes it.
- Not claimed: any new bounds on `L*`, the share 5.41, or any coupling. None appears.
- Not claimed: that the dS–Unruh balance is the unique single-scale action. It is the
  record's own instance of the mechanism; other actions would need their own coefficients,
  and the census shows the natural ones (1, Z/2, Z, Z/4pi) bracket rather than hit 1/2.
- Not claimed: a Lean certification. The surviving statements are algebraic and Lean-ready;
  the formal statements are named OPEN below.

## 7. OPEN, named

1. **OPEN (propagating-carrier a2).** The true S-matrix `a2` needs a carrier with a
   time-kinetic term and a computed sound speed; the record's static action has neither
   (gamma = 0, `L*` fitted). Until that sector exists, "S-matrix positivity" cannot be
   computed on the record's objects — only the two quartic readings above.
2. **OPEN (Lean).** The exact algebraic core is formalisable: the nullspace generator; the
   identity `mu_du = mu_hat`; `g^2 - gbar^2 = a0 gbar` at `a0 = 2cH`; `a2_IL(n) = (n^2-5n+5)/4`
   and its roots; `du/dgbar > 0`; `a2_IL(eps) = 1/4 + eps/4`. Not attempted here.
3. **OPEN (the bridge).** GF1's one-integer identification `kappa_vac = 1/n = 2` remains
   V4-OPEN; this lane sharpens the requirement (the horizon action cannot supply it) but
   does not close it.
4. **OPEN (the record's 8.5 %).** `k03`'s printed "8.5 % (0.036 dex)" from 1/2 is not
   reproduced by its own chain at this register: `1 - Z/(4 pi * 1/2) = 7.87 %`; see
   DEPARTURES D6. Neither number is adjusted.

## 8. Files

`FROZEN_CRITERIA.md` (a8ac14e752, alone first) · `REPORT.md` · `DEPARTURES.md` ·
`SOURCES.md` · `qw8_p1.py` + `qw8_p1.out` + `qw8_p1_results.json` · `qw8_p2.py` +
`qw8_p2.out` + `qw8_p2_results.json` · `qw8_merge.py` · `qw8_twins.sh` + `qw8_twins.out` ·
`twins/qw8_twins.py` (8 twins) · `twins/controls/qw8_controls.py` (7 controls) ·
`QW8_LAMBDA_A0_results.json`. `_scratch/` holds the private git index, the superseded
combined twin runner and intermediate JSON; it is untracked and never committed.

## 9. Words, once

- A-SCALING **DERIVED (scope)**; A-COEFFICIENT **NEGATIVE**; A-VALUE **POSTULATE**.
- B-NEGATIVE (Form B not selected); B-BRACKETED (n < 1.381966011; n = 2 and alpha = 2
  excluded); B-BLIND (a2_FS, c_s^2, caustics).
- B6 **INCONSISTENT** (Part A's n = 2 law fails Part B's a2 criterion).
- Headline: **NEGATIVE**.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
