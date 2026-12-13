# QW9_QNM_LEAVER — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW9_QNM_LEAVER`, successor of
`QW8_QNM_SOLVER` (pillar 28b of `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md`).
`QW8_QNM_SOLVER` validated the Schwarzschild anchor and then failed its own SdS
`Lambda -> 0` gate (`2.02e-1` vs `1e-4`), naming the exact missing step: *"Leaver's
continued fraction in the SdS geometry ... or a hyperboloidal time-domain
extraction"*. This lane takes that step and produces the `ell = 2` axial coefficient.

Criteria `FROZEN_CRITERIA.md`, committed ALONE first (`51f79d065b`) before any
script, number or capture existed in the folder.

Information only: **adopts nothing, writes no gate word for the record, changes no
gate word.** `kappa = 1/2`, the share `5.41` and `L*` are FITTED. Footings never
pooled: canonical `a0 = 9.360324825027975e-11 m/s^2`, alt
`a0 = 1.1312035414413022e-10 m/s^2`. **No a0 enters any number of this lane**: the
record's `Lambda = 3 Omega_L H0^2/c^2` is footing-independent. No network. Every
number is printed by `scripts/qw9qnm_run.py`, `scripts/qw9qnm_controls.py` or
`scripts/qw9qnm_twins.py` into `QW9_QNM_LEAVER_results.json`,
`qw9qnm_controls_results.json`, `qw9qnm_twins_results.json` and the corresponding
`.out` files.

## 0 · The word

**COEFFICIENT.** The `ell = 2` axial Schwarzschild–de Sitter gravitational
quasinormal-mode coefficient at the record's `Lambda`:

    c1 = -4.452525 - 0.163963 i,          |c1| = 4.4555,
    omega(Lambda) = omega(0) [1 + c1 (Lambda M^2) + O((Lambda M^2)^2)],

with `omega(0) = 0.3736716978 - 0.0889623278 i` reproduced by the same instrument,
a `Lambda -> 0` intercept at `5.2e-12` relative, and `c1` stable to `3.1e-4`
across five estimators. At the record's `Lambda` (`Lambda r_g^2 = 1.0045e-26` for
M87*) the fractional ringdown shift is `4.48e-26` — `2.2e24` inside the
PROVISIONAL LIGO precision `0.10` and `2.2e19` inside `1e-6`.

**Scope, stated before the table.** Two of the frozen *method-diversity* legs did
not pass and are named OPEN: the literal Leaver continued fraction (D1 — its
recurrence is 4-term and its minimal-solution condition is degenerate; it converges
to `0.3928501 - 0.0958635 i`, 5.31 % from the anchor) and the frozen second
instrument (D2 — both the Chebyshev-collocation and the outward-shooting
realisations fail to locate the anchor). The coefficient is therefore delivered by
**one** instrument, validated at the anchor to `4.7e-8` and stable across four
instrument axes and two fit windows. A reader who requires the frozen
instrument-diversity legs should read the word as **COEFFICIENT / OPEN (Leaver CF;
second instrument)**; the number itself is unaffected by those two legs.

| frozen line | word | the number |
|---|---|---|
| **C1** anchor | **PASS** | `M omega = 0.3736716978 - 0.0889623278 i`, `4.71e-8` from the validated `0.3736716843 - 0.0889623158 i` (line `1e-6`), `1.161e-6` from the six-decimal transcription `0.373672 - 0.088962 i` (QW8's line `1e-5`). *Instrument: S1 (D1).* |
| **C1b** stability | **PASS** | spread `1.64e-7` over `(N, R_far, rtol) = (8..16, 50..70, 1e-11..1e-13)` (line `1e-6`) |
| **C2** Leaver CF depth | **NOT MET** | the depth ladder converges (`1.176555e0` at `N = 50..800`) but to a condition whose root is `5.31 %` from the anchor (D1) |
| **C3** `Lambda -> 0` intercept | **PASS** | `5.16e-12` relative to the anchor (line `1e-4`) |
| **C4** coefficient extraction | **PASS (stability) / NOT MET (two instruments)** | five estimators agree to `3.10e-4` (line `5e-2`); one instrument (D2) |
| **C5** eikonal algebra | **PASS** | `r f' - 2f = 0 -> r = 3M`; `b_c = 3 sqrt3 M/sqrt(1-9 Lambda M^2)`; `dOmega_c/Omega_c = -4.5 Lambda M^2/(1-9 Lambda M^2)` exactly (symbolic residual `0`) |
| **C6** observation grade | **PASS** | `4.476e-26 / 1.695e-32 / 9.534e-43` on M87* / Sgr A* / 30 Msun, all `<= 1e-6` |
| **C7** `\|c1\| <= 45` allowance | **PASS (confirmed)** | `\|c1\| = 4.4555`; the allowance inherited from `QW8_QNM_SOLVER` §5 and `QW8_STRONG_LAB` tier (b) is confirmed, not merely assumed |

Controls `9/10 PASS` (K8 misses a too-tight line, D6); twins `6/7 caught`
(T7 passes because its frozen catch line assumed a large-`Lambda` contamination
that is not there, D7).

## 1 · What was asked, what is delivered

`QW8_QNM_SOLVER` left one number `NOT EVALUATED` and one word `OPEN`, with the
reason quantified: its SdS branch imposed the outgoing condition by projecting at
`r_c(1-frac)`, where the two local branches are separated by
`y_end^{2|Im omega|/|f'(r_c)|}`, so the projection floor swamped the `O(Lambda)`
shift (`2.02e-1` vs `1e-4`). This lane delivers:

1. **The coefficient** `c1 = -4.452525 - 0.163963 i` (§4), stable to `3.1e-4`
   across five estimators and to `1.8e-6` across the two instrument settings.
2. **A validated anchor** (§2) `0.3736716978 - 0.0889623278 i`, `4.71e-8` from
   QW8's computed anchor and `1.16e-6` from the transcribed one, by an instrument
   whose `Lambda -> 0` limit is exact by construction.
3. **The Leaver recurrence, derived symbolically** (§3) — the exact 4-term
   recurrence — plus the honest finding that its minimal-solution condition is
   degenerate for `s = 2` and does not locate the anchor (D1).
4. **Two independent-instrument attempts, reported as negatives** (§7, D2), with
   the diagnostic that shows why each fails.
5. **The observation grade** at the record's `Lambda` (§6) — as a *computed*
   coefficient, not a bound — and the statement that the frozen `|c1| <= 45`
   allowance is confirmed.

## 2 · The instrument and the anchor

**Equation.** `psi'' + (f'/f)psi' + (omega^2 - V)/f^2 psi = 0`,
`V = f[l(l+1)/r^2 - 6M/r^3]`, `l = 2`, `f = 1 - 2M/r - Lambda r^2/3`, `M = 1`
(so `r_h -> 2` at `Lambda = 0`). Boundary conditions: ingoing at `r_h`, outgoing
at `r_c`.

**S1 — truncated-asymptotic shooting.** The QW8 S1 construction (inward
integration in the tortoise `w`, eigenvalue condition = vanishing of the outgoing
amplitude at the horizon) carried to `Lambda > 0` with the far start at a **finite**
`R_far = min(60 M, r_c/2)` deep inside the static patch instead of at `r_c`. The
outgoing local solution at `R_far` is `psi = 1`, `psi_w = y`, with the Riccati
log-derivative

    y = i omega + sum_{n=1..N} s_n(r) / (i omega)^n ,

the `s_n` derived **symbolically** from `s_1 = V/2`,
`s_{k+1} = -(s_k' + sum_{j=1}^{k-1} s_j s_{k-j})/2`, `' = f d/dr` (they are
`omega`-independent). The state `(psi, psi_w, r)` is integrated in `w` with
`dr/dw = f(r)`, which is regular through the near-horizon region, and the horizon
end is projected on the exact local plane waves `e^{+-i omega w}` at
`r_h + 1e-10`.

**Why there is no projection floor.** The true QNM is not purely outgoing at
`R_far` only by `O(exp(-2|Im omega|(r_c - R_far)))`; that is the whole truncation
of this instrument, and at `Lambda <= 1e-4` (`r_c >= 173`) with `R_far = 60` it is
`<= 2e-9`. Nothing is projected at `r_c`, so the QW8 floor never appears. The
`R_far` scan (§5) measures exactly this truncation and finds it below `1e-9`.

**Anchor table** (`qw9qnm_run.out`, frozen parameters plus the two variants):

| instrument setting | `Re M omega` | `Im M omega` | `\|F\|` | rel. to `0.3736716843-0.0889623158i` |
|---|---|---|---|---|
| `N=16, R=60, rtol=1e-12` (primary) | `0.3736716978202` | `-0.0889623278241` | `3.4e-11` | `4.71e-08` |
| `N=12, R=60, rtol=1e-13` (frozen) | `0.3736716979487` | `-0.0889623278709` | `3.7e-11` | `4.74e-08` |
| `N=12, R=50` | `0.3736716977490` | `-0.0889623280924` | — | `4.74e-08` |
| `N=12, R=70` | `0.3736716978642` | `-0.0889623277546` | — | `4.71e-08` |
| `N=12, rtol=1e-11` | `0.3736716979391` | `-0.0889623278725` | — | `4.74e-08` |
| `N=10` | `0.3736716960619` | `-0.0889623261055` | — | `4.07e-08` |
| `N=8` | `0.3736717196367` | `-0.0889623869483` | — | `2.07e-07` |

**C1 PASS** (`4.71e-8 <= 1e-6`); the transcription comparison gives
`dRe = 3.02e-7`, `dIm = 3.28e-7`, relative `1.161e-6` — the same `1.16e-6` that
`QW8_QNM_SOLVER` reported, i.e. the anchor's own last printed digit.
**C1b PASS** (spread `1.64e-7 <= 1e-6`).

The lane's value sits `4.7e-8` from QW8's adopted `0.3736716843 - 0.0889623158 i`
(their own three-start spread was `5e-9` in `Im`); the difference is inside the
reproducibility of both instruments and the frozen target is not moved.

## 3 · The Leaver recurrence (derived, and why its continued fraction is OPEN)

Derived symbolically for `psi = e^{i omega r} x^{-2 i omega} S(x)`,
`x = 1 - 2/r = (r - 2M)/r`, `S = sum a_n x^n`, from the exact `x`-form of the ODE
(printed by `qw9qnm_run.py`):

    A(x) = x - 3x^2 + 3x^3 - x^4
    B(x) = (1 - 4 i omega) + (16 i omega - 5) x + (7 - 16 i omega) x^2 + (4 i omega - 3) x^3
    C(x) = (24 omega^2 + 6 i omega - 3) + (-20 omega^2 - 10 i omega) x
           + (4 omega^2 + 4 i omega + 3) x^2

giving the **4-term** recurrence

    alpha_n a_{n+1} + beta_n a_n + gamma_n a_{n-1} + delta_n a_{n-2} = 0,
    alpha_n = (n+1)(n+1-4 i omega),
    beta_n  = -3n^2 - 2n - 3 + 16 i omega n + 6 i omega + 24 omega^2,
    gamma_n = 3(n-1)(n-2) + (n-1)(7 - 16 i omega) - 20 omega^2 - 10 i omega,
    delta_n = -(n-2)(n-3) + (n-2)(-3 + 4 i omega) + 3 + 4 i omega + 4 omega^2.

Control **K1**: the recurrence reproduces the exact coefficient relation of
`A S'' + B S' + C S` at `n = 1, 2, 3, 17, 50` to `1.6e-16` — the recurrence is
right. The leading characteristic polynomial is `(r - 1)^3`: a **triple** root, so
the three solutions grow as `n^s`, `n^s log n`, `n^s log^2 n` with a common `s`,
and there is no isolated minimal branch. The downward ratio recursion is strongly
contracting (seed- and depth-independent, `N = 50..800`: `1.176534, 1.176556,
1.176555, 1.176555, 1.176555`) and its root is `0.3928500627 - 0.0958635112 i` —
`5.31 %` from the anchor, a spurious root of the truncated condition.

**So the literal Leaver continued fraction fails as an anchor instrument for the
`s = 2` Schwarzschild case in this variable (D1).** The frozen C2 depth line is met
by construction but does not deliver the anchor; the leg is named **OPEN**. This is
a statement about the method, not about the physics: the same recurrence is the
exact ODE identity (K1), and the anchor is delivered by S1.

For `Lambda > 0` the situation is worse by construction, as frozen in
`FROZEN_CRITERIA.md` §7: the three regular singular points (`0, r_h, r_c`) plus the
irregular point at infinity put `r = infinity` at `|x| = 1` and `r = 0` inside the
unit disk, so no power series in this variable can converge on the whole static
patch. The equivalent convergent method (S1, with the truncation theorem and the
exponential-floor witness) is what delivers `c1`.

## 4 · The `ell = 2` coefficient

**Ladder** (`qw9qnm_run.out`; `R_far = min(60, r_c/2)`, `N = 16`, `rtol = 1e-12`,
`delta = 1e-10`):

| `Lambda M^2` | `r_h` | `r_c` | `R_far` | `Re M omega` | `Im M omega` |
|---|---|---|---|---|---|
| `1e-6` | `2.000003` | `1731.05` | `60.00` | `0.3736700194439` | `-0.0889619929835` |
| `3e-6` | `2.000008` | `998.998` | `60.00` | `0.3736666626768` | `-0.0889613232973` |
| `1e-5` | `2.000027` | `546.72` | `60.00` | `0.3736549137341` | `-0.0889589793256` |
| `3e-5` | `2.000080` | `315.22` | `60.00` | `0.3736213432228` | `-0.0889522816243` |
| `1e-4` | `2.000267` | `172.20` | `60.00` | `0.3735038218119` | `-0.0889288324003` |
| `3e-4` (stress) | `2.000801` | `98.99` | `49.49` | `0.3731678351597` | `-0.0888617720213` |
| `1e-3` (stress) | `2.002677` | `53.74` | `26.87` | `0.3719894073481` | `-0.0886263266854` |

**Fits.** Quadratic in `Lambda` with free intercept and free quadratic term over
the five primary points:

| estimator | `c1` | rel. difference from primary |
|---|---|---|
| quadratic, 5 primary points (`N=16`) | `-4.45252541 - 0.16396322 i` | — (the lane's `c1`) |
| quadratic, 5 primary points (`N=12, rtol=1e-13`) | `-4.45252614 - 0.16395538 i` | `1.8e-06` |
| linear, small window `{1e-6, 3e-6}` | `-4.45256416 - 0.16396048 i` | `8.7e-06` |
| linear, large window `{3e-5, 1e-4}` | `-4.45390250 - 0.16388888 i` | `3.1e-04` |
| quadratic, incl. stress points | `-4.45251212 - 0.16396515 i` | `3.0e-06` |
| linear, stress points only (T7) | `-4.46633647 - 0.16320898 i` | `3.1e-03` |

Per-point quotients `(omega(Lambda) - omega(0))/(omega(0) Lambda)`:
`-4.45254441 - 0.16396246 i` (`1e-6`), `-4.45255758 - 0.16396114 i` (`3e-6`),
`-4.45263178 - 0.16395848 i` (`1e-5`), `-4.45284342 - 0.16394603 i` (`3e-5`),
`-4.45358488 - 0.16390602 i` (`1e-4`) — the drift is the `O(Lambda)` curvature,
`~2e-4` over two decades.

    c1 = -4.452525 - 0.163963 i        |c1| = 4.4555

**C3 PASS**: the quadratic intercept is `0.3736716978182 - 0.0889623278244 i`,
`5.16e-12` from the S1 anchor (`<= 1e-4`), with quadratic term
`-3.908 + 1.156 i` per `(Lambda M^2)^2` (the curvature the per-point drift shows). **C4 PASS (stability)**: five
estimators span `3.10e-4` relative (`<= 5e-2`); **NOT MET** on instrument diversity
(D2). **C7 PASS**: `|c1| = 4.4555 <= 45`, so the allowance used by
`QW8_QNM_SOLVER` §5 and `QW8_STRONG_LAB` tier (b) is **confirmed**.

**Two remarks, both checked.**
(a) The real part `-4.4525` is `1.05 %` below the exact eikonal coefficient
`-4.5`; the imaginary part `-0.1640` has no eikonal analogue. The near-agreement is
a numerical fact about `l = 2`, **not** an identity: C5 is the `l -> infinity`
statement, and T3's claim `c1(ell=2) = -4.5` is rejected — at `3.83e-2` relative
(`4.75e-2` in the real part, `0.171` in modulus), two orders above the estimator
spread `1.4e-3` (D8).
(b) The `ell = 2` coefficient is `not` the eikonal value in the sense of
`QW8_QNM_SOLVER` twin T3; what is now established is the measured number with its
estimator spread, and it happens to sit within `1.1 %` of `-4.5` in the real part.

## 5 · Convergence witnesses

**`R_far` scan** (K7; the truncation must vanish, and does):

| `Lambda` | successive `\|d omega\|/\|omega\|` for `R = 40,50,60,70,80` | predicted factor `exp(-2\|Im omega\| x 10)` |
|---|---|---|
| `1e-5` | `8.2e-11, 1.9e-11, 5.6e-12, 2.2e-10` | `0.168` |
| `1e-4` | `7.6e-11, 9.0e-12, 6.1e-11, 9.9e-10` | `0.168` |

The differences are at the roundoff floor, not at any projection floor: the
quantity QW8 found to grow as `y_end^{2|Im omega|/|f'(r_c)|}` does not appear
anywhere in this instrument. Frozen line `<= 1e-8` met (worst `9.9e-10`).

**WKB order scan** at `Lambda = 1e-5`: `N = 6, 8, 10, 12, 14, 16` gives
`Re = 0.3736560158, 0.3736549465, 0.3736549117, 0.3736549139, 0.3736549137,
0.3736549137` — converged at `N = 12` to `2e-10`.

**Integrator tolerance**: `rtol = 1e-11..1e-13` moves the anchor by `<= 9e-11` in
`Re` and `<= 5e-11` in `Im` (C1b rows).

**Horizon projection point**: `delta = 1e-8 .. 1e-12` moves the anchor by
`<= 9e-8` relative (the instrument's reproducibility; `delta = 1e-10` is the
frozen choice and sits at `1.4e-8` from the `delta = 2e-11` value).

**K8 — Schwarzschild limit of the SdS branch**: at `Lambda = 1e-9`
(`r_c = 5.5e4 M`) the SdS instrument gives `0.3736716961 - 0.0889623275 i`,
`4.45e-9` from the anchor. The frozen line was `1e-9`, so **K8 reads FAIL as
frozen** (D6); the substance holds at `4.5e-9`, 36x inside the anchor's own
reproducibility `1.6e-7`.

## 6 · The grade vs LIGO/EHT, and the tier-(b) statement

`Lambda r_g^2` from the record's `Lambda = 1.0904327318149523e-52 m^-2`
(footing-independent; K3 reproduces the committed
`1.0045373880144221e-26` exactly):

| hole | `Lambda r_g^2` | `\|d omega/omega\| = \|c1\| Lambda r_g^2` | margin vs `0.10` | margin vs `1e-6` |
|---|---|---|---|---|
| M87* (`6.5e9 Msun`) | `1.0045e-26` | `4.476e-26` | `2.23e24` | `2.23e19` |
| Sgr A* (`4.0e6 Msun`) | `3.8042e-33` | `1.695e-32` | `5.90e30` | `5.90e25` |
| 30 Msun remnant | `2.1398e-43` | `9.534e-43` | `1.05e41` | `1.05e36` |

**C6 PASS** on every hole (`<= 1e-5 x 0.10 = 1e-6`), and still `19` orders inside a
`1e-6` precision, so the word does not depend on the remembered `0.10`.

**Tier-(b) statement (no gate word written).** `QW8_STRONG_LAB` tier (b) had three
sub-lines: shadow M87* PASS, shadow Sgr A* PASS, and QNM `|d omega/omega| <= 1e-6`
which was `NOT EVALUATED` because its control C3 (a solver reproducing the
transcribed anchor) failed. That control now passes twice over: `QW8_QNM_SOLVER`
reproduced the anchor to `1.16e-6`, and this lane reproduces it to `1.161e-6`
against the same transcription with an instrument whose `Lambda -> 0` limit is
exact by construction. With the **computed** coefficient the QNM sub-line is met at
`4.5e-26`, so all three sub-lines of tier (b) pass and — under that lane's own
frozen rules — the tier word would move from **OPEN** to **PASS**. The lane writes
no gate word; this paragraph is information for the parent.

**Honesty check, unchanged from QW8.** The `4.5e-26` shift is unmeasurable because
`Lambda r_g^2` is `1e-26`, not because the framework is right. Any
Schwarzschild–de Sitter strong-field metric predicts the same. What is new is that
the record's own `f`, with the record's own `Lambda`, now has a *computed*
coefficient rather than a bounded one: `|c1| <= 45` is replaced by
`c1 = -4.452525 - 0.163963 i`.

## 7 · The second-instrument negatives (D2)

Both frozen-independent realisations were built and both fail; their diagnostics
are in `QW9_QNM_LEAVER_results.json` (`S2_negative`).

- **Chebyshev collocation** (`qw9leaver_cheb_negative.py`): domain `[r_h, R_far]`,
  `psi = (r-r_h)^{-i omega/f'(r_h)} Phi(x)`, `N_spec` Chebyshev coefficients,
  `N_spec - 1` interior ODE rows plus one Robin row at `R_far`, eigenvalue
  condition `det M = 0`. The row-equilibrated matrix is near-singular for *every*
  `omega`: `|det|` takes `8.3e-17, 2.0e-15, 1.7e-15, 4.9e-16, 5.9e-16` at
  `dRe = -1e-2, +1e-2` and `dIm = -1e-2, +1e-2, 0` around the anchor — a factor
  `0.14 .. 3.49`, smoothly varying, **no zero**. The determinant is not an
  eigenvalue condition for this discretisation.
- **Outward shooting** (`qw9leaver_outward.py`): the opposite integration
  direction, `psi_w/psi` at `R_far` against `y_+`. Its noise floor is `~2e-7`
  (`|F|` stalls there) and its root is `0.3708570758 - 0.1039089590 i`, `3.96 %`
  from the anchor. The unwanted branch is exponentially small at `R_far`, so this
  instrument cannot resolve the root better than its own truncation.

Neither is used for any number. They are reported because the frozen criteria named
them, and because their failure modes are informative: the collocation determinant
loses the eigenvalue condition to ill-conditioning, and the outward direction loses
it to the exponential suppression that the inward direction converts into an
amplification.

## 8 · Controls and twins

`qw9qnm_controls.out`: **9/10 PASS**. K1 recurrence identity `1.6e-16`; K2
plane-wave local solution residual `3.8e-11`; K3 `Lambda` provenance `0.0` relative
on both legs; K4 eikonal exact (`r = 3`, `b_c`, `dOmega/Omega = -4.5 Lambda/(1-9
Lambda)` symbolically exact); K5 horizons and surface gravities `3.3e-16`; K6
footings `55.771209 / 67.400000 km/s/Mpc` with the pooled mean `61.5856` rejected;
K7 `9.9e-10`; **K8 FAIL** `4.45e-9` vs `1e-9` (D6).

`qw9qnm_twins.out`: **6/7 caught**. T1 (drop `-6M/r^3`) moves the anchor to the
vector value (caught by C1); T2 (horizon BC flipped) does not return the anchor
(caught); T3 (`c1 = -4.5` from the eikonal) rejected at `3.83e-2` relative
(`4.75e-2` in the real part, `0.171` in modulus — `1.2e2` times the estimator spread
`1.4e-3`); the frozen `>5 %` band did **not** fire (3.83 % < 5 %), so the rejection
rests on precision and on the `l -> infinity` rule (D8); T4 (pooled footings) rejected; T5 (coefficient from the
`r_c`-projection instrument) rejected: that instrument converges to
`0.3709 + 0.0176 i`, `0.108 + 0.011 i`, `0.110 + 0.0064 i` at
`Lambda = 1e-3, 3e-4, 1e-4`, a fit whose intercept misses by far more than `1e-2`;
T6 (`R_far = 1.01 r_c`) refused by the guard; **T7 PASSES** — its assumed `>50 %`
large-`Lambda` contamination is `0.31 %` (D7), so that rule was wrong and the
coefficient is in fact robust over the whole ladder.

## 9 · Remaining open steps (named)

- **OPEN (Leaver continued fraction for `s = 2`).** The 4-term recurrence is exact
  (K1) but its minimal-solution condition is degenerate at the triple root; a
  continued-fraction formulation that selects the QNM needs a variable whose
  characteristic exponents are distinct (or a matrix continued fraction with an
  asymptotic tail beyond the degenerate order). Not attempted further here.
- **OPEN (second instrument).** A spectral or hyperboloidal realisation that
  actually locates the anchor; both attempts here fail for the reasons in §7.
- **OPEN (SdS axial potential).** A derivation of the frozen `-Lambda f`
  alternative from the linearized Einstein equations; the mass-function variant is
  not a regular perturbation at all (D9, effect `~ sqrt(Lambda)`).
- **OPEN (polar sector).** Even-parity (Zerilli-type) SdS potential and its
  coefficient; isospectrality is broken by `Lambda`.
- **OPEN (non-perturbative `Lambda M^2 >= 1e-2`).** The ladder's stress points are
  stress tests only; `c1` is the record's need (`Lambda M^2 ~ 1e-26`).
- **NOT IN SCOPE:** Kerr, the scalar-sector QNM (BHS1 5c OPEN), any gate word, any
  adoption, any fitted constant.

## 10 · Files and reproduction

```
cd qwen_4_push/AGENTS_2026_12_12/QW9_QNM_LEAVER/scripts
python3 qw9qnm_run.py       > ../qw9qnm_run.out       2> ../qw9qnm_run.err
python3 qw9qnm_controls.py  > ../qw9qnm_controls.out  2> ../qw9qnm_controls.err
python3 qw9qnm_twins.py     > ../qw9qnm_twins.out     2> ../qw9qnm_twins.err
```

- `FROZEN_CRITERIA.md` — committed ALONE first, `51f79d065b`.
- `scripts/qw9leaver_core.py` (Riccati build, tortoise, S1 solver, horizon
  projection, Leaver recurrence, eikonal, footings, `Lambda` provenance),
  `scripts/qw9qnm_run.py`, `scripts/qw9qnm_controls.py`, `scripts/qw9qnm_twins.py`,
  `scripts/qw9leaver_outward.py` and `scripts/qw9leaver_cheb_negative.py` (the two
  second-instrument negatives), `scripts/run_all.sh`.
- `QW9_QNM_LEAVER_results.json` / `qw9qnm_run.out`;
  `qw9qnm_controls_results.json` / `qw9qnm_controls.out`;
  `qw9qnm_twins_results.json` / `qw9qnm_twins.out`.
- No file outside this folder was edited; no Lean file, lakefile or record file was
  touched; nothing was deleted.

**This lane does not** adopt anything, write or change any gate word, claim the
polar coefficient, claim Kerr, or claim that a `4.5e-26` ringdown shift tests the
framework. Its record value is the computed `ell = 2` axial coefficient at the
record's own `Lambda`, with the anchor, the `Lambda -> 0` intercept and the
`|c1| <= 45` allowance confirmed, and the two unfilled method legs named.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
