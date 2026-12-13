# QW5_TAU_DEFECT — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT`, wave 2026-12-12. Criteria commit
`ce7c2dfa07` (`FROZEN_CRITERIA.md`, committed alone, before any script or number existed in
this folder). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED. Footings never pooled: canonical `a0 = 9.3603e-11 m/s^2` and alt
`a0 = 1.1312e-10 m/s^2` are printed separately in every test below.

## 0. Word

**P_DEF DERIVED + FAMILY INDEPENDENCE (numbers, tau* claimed).**

The inner-edge defect exponent is **derived: p_def = 1**. The defect is the label
`lambda_0` assigned to the shell nearest the inner boundary (the shell that never crosses);
it enters the frozen acceleration as a first-order perturbation, and the fold is a simple
zero of the label-map Jacobian in time (alpha = 1.000, finite closing rate), so the fold
time shifts **linearly** in the defect: `tau_fold = tau* + A_def D`, `p_def = 1`, with
`A_def = c_0 (1/c) dJ_disc/dlambda_0` a fold-geometry functional. With p fixed by the
derivation, the node and cell ladders extrapolate to the same continuum fold time as the
edge family within the frozen 5% on both footings, and the p = 1/2 (quadratic-cusp)
alternative is refuted.

| footing | tau* | uncertainty (frozen rule) | members of the spread |
|---|---|---|---|
| canonical | **210.1824** | **+- 5.7172 (2.720%)** | 14 |
| alt | **242.2951** | **+- 6.5919 (2.721%)** | 14 |

The uncertainty is the half-width of the frozen spread {published L1 edge limit, p=1 edge
fit, T_node, T_cell, and the nine leave-one-out values}, centred on the edge limit; it is
dominated by the node family's leave-one-out low value 204.47 (dropping N = 3840). The
claim is an extrapolated continuum statement under the derived p = 1 law (DEPARTURES D10),
not a directly measured continuum value.

## 1. The defect, and what it is measured to be

**The object.** With `X_i` the shell positions, `lambda_i` the labels, the frozen engine's
acceleration is

    a_i = -(1 + lambda_i)/X_i^2 + W'(p_i),   W'(p) = p/(1-|p|),

so the enclosed mass counted at the innermost shell is `1 + lambda_0`. The three frozen
families differ **only** in that label: node `lambda_0 = D`, cell `D/2`, edge `0`
(`D = 100/N`). The edge family is the exact continuum inner boundary `Q(inner) = 0`; the
node and cell families place an O(D) charge at the inner edge. That label — carried by the
shell that never crosses, because there is no material inside it — is the defect:

    delta = lambda_0 = c_0 D,   c_0 = 1 (node), 1/2 (cell), 0 (edge).                (D1)

**Why it is first order.** Three channels separate a family from `lambda_0 = 0`, and each
is O(lambda_0): (a) the uniform enclosed-mass offset `+lambda_0`; (b) the radius offset
`X(lambda_0 + i Dlam, 0) - X(i Dlam, 0) = lambda_0 J + O(lambda_0^2)`; (c) the inner field
data `Q(inner) = lambda_0`, which gives `p(inner) = lambda_0/X^2` and therefore
`W'(p(inner)) = lambda_0/X^2 + O(lambda_0^2)` — an *exact cancellation* of channel (a) at
the innermost shell. The cancellation is a property of the frozen engine (the phantom
counted once) and is verified symbolically (`qw5_td_derive.out`, check S2:
`(-(1+lambda_0)/X^2 + W'(lambda_0/X^2)) X^2 = -1 + O(lambda_0^2)`), and it is visible in
the stored state at tau = 0: the inner-shell acceleration of node differs from edge by
`+3.86e-7` out of `3.18e-4` (0.12%), and cell by half of that (ratio 1.998). The surviving
first-order defect is the label/radius offset and its gradient across the cell.

**The measured signature of first order** is the matched-time Jacobian response
`delta_J(f) = J_disc,f(tau_q) - J_disc,edge(tau_q)` at `tau_q = 0.5 tau_f,node`, which is
proportional to `lambda_0` to sub-percent accuracy:

| rung N | delta_J node (canonical) | delta_J cell | ratio node:cell | deviation from 2 |
|---|---|---|---|---|
| 120 | -4.01164e-01 | -2.06409e-01 | 1.943542 | 5.65% |
| 240 | -3.52718e-01 | -1.80702e-01 | 1.951937 | 4.81% |
| 480 | -2.79084e-01 | -1.42224e-01 | 1.962289 | 3.77% |
| 960 | -1.92702e-01 | -9.76447e-02 | 1.973506 | 2.65% |
| 1920 | -1.17608e-01 | -5.92997e-02 | 1.983286 | 1.67% |
| 3840 | -6.41531e-02 | -3.22211e-02 | **1.991030** | **0.90%** |

(alt footing: 1.943513 .. 1.991036, same column to 4 dp). A p = 1/2 defect would give
`sqrt(2) = 1.414`; a p = 2 defect `4.0`; the measured 1.991 is the p = 1 signature. The
defect's **order is 1**, measured, at every rung and on both footings.

## 2. The derivation of the exponent (printed before any ladder test)

**The fold zero is simple.** `J_min(tau) = c (tau_f - tau)^alpha`. Measured from the stored
audit arrays over four decades of J: the four-decade fit gives alpha = 0.9985 .. 0.9990
(its 0.1% deficit is the O(J) curvature of the pre-grind approach), and the **local**
exponent at the finest decade (J 3e-5 -> 1e-5) is **0.9999 .. 1.0001 in all 36
(family x rung x footing) cells**; the published window rule ("last 200 steps with
dt > 1e-7") gives alpha = 0.999677 at node N = 240 and `|alpha - 1| <= 6.21e-4` over all 36
cells (C2). The closing rate is finite: `c = 1.396e-2 .. 2.114e-2`. The zero is simple.

**The zero-shift law.** For `J = c (tau_f - tau)^alpha + delta_J`, the shifted zero solves
`c (tau_f + delta_tau_f - tau)^alpha + delta_J = 0`, i.e.

    delta_tau_f = (-delta_J / c)^(1/alpha).                                           (Z)

With alpha = 1 and `delta_J = O(lambda_0)` (section 1):

    delta_tau_f = -delta_J/c = O(lambda_0) = O(D)   =>   p_def = 1.                     (E)

This is the derivation. Its closed-form amplitude is the fold-geometry functional

    A_def(family) = (1/c) d J_disc/d lambda_0 |_(tau_f)
                  = c_0 (1/c) [ J_{,lambda}(lambda_m, tau_f)
                                + d/d lambda_0 int_0^{tau_f} (tau_f - s) d_lambda[delta a](s) ds ],

with `lambda_m` the first-cell midpoint and `delta a` the first-order acceleration response
of section 1: the first term is the chord (relabelling) channel, the second the dynamical
(mass/field) channel. The chord identity behind the first term is exact to O(Dlam^2) and
checked in 50-digit arithmetic (C3: the residual falls as Dlam^2, factors 14-15 and 62-64
per 4x and 8x in Dlam, finest 4.04e-7 relative). Measured decomposition at N = 3840
canonical: `A_chord = J_{,lambda}/c = 6.84` per unit lambda_0 against a measured
`A_def(node) = R/lambda_0 = 424.2` and `A_def(cell) = 435.9`, so the chord channel is
**1.6%** and the dynamical channel **98.4%**; the edge family, which has no dynamical
channel (lambda_0 = 0), has a residual 0.1006 against the chord prediction 0.0890 (11.5%
agreement).

**The 1/2 alternative is refuted twice.** It requires either (i) `delta_J ~
lambda_0^(1/2)` — the cusp's mass content of a first-order radius defect — which the
measured ratio 1.991 excludes (1.414 predicted), or (ii) a marginal zero alpha = 1/2,
which by (Z) gives p = 2, not 1/2, and which the measured alpha = 0.9999 .. 1.0001
excludes. The CAUSTIC_TRANSPORT cusp law (slope -0.4973, verified exactly on the analytic
quadratic map) describes the *density* at the fold; it does not set the *fold-time* response
to a label defect, because the defect is first order in both its mass and its radius and
the fold zero is simple. `FROZEN_CRITERIA` section 4's marginal-branch text inverted this
algebra; it is declared in DEPARTURES D1 and does not touch any frozen test.

## 3. The ladder tests (frozen rules R1-R6, `qw5_td_test.out`)

**R1 defect linearity — PASS (12/12 cells).** The table of section 1: ratio 1.9435 ->
1.9910, in the frozen band [1.90, 2.10] at every rung and both footings.

**R2 exponent — PASS.** Local exponent `p_loc = ln[R(1920)/R(3840)]/ln 2`, with
`R_f(D) = tau_fold(edge) - tau_fold(f)`:

| family | R at N = 120 .. 3840 (canonical) | p_loc at each doubling | finest |
|---|---|---|---|
| node | 92.81, 76.95, 56.33, 36.22, 20.98, 11.05 | 0.270, 0.450, 0.637, 0.788, **0.925** | 0.9253 PASS |
| cell | 62.32, 48.89, 33.29, 20.02, 11.08, 5.68 | 0.350, 0.555, 0.733, 0.853, **0.965** | 0.9652 PASS |

(alt identical to 4 dp: 0.9252 / 0.9651). The exponent is still rising toward 1 at the
finest rung — the finite-D signature of section 5 — but inside the frozen band [0.90, 1.10].

**R3 limit — PASS.** `p = 1` fixed, OLS `T + A D` on the three finest rungs:

| foot | family | T | A | rms | R^2 | dev vs edge | LOO T spread | 2-finest T |
|---|---|---|---|---|---|---|---|---|
| canonical | node | 206.7738 | -314.112 | 0.712 | 0.995147 | **1.622%** | 2.23% | 209.082 |
| canonical | cell | 208.9943 | -178.027 | 0.288 | 0.997528 | **0.565%** | 0.89% | 209.927 |
| canonical | edge | 210.2004 | +3.892 | 0.001 | 0.999965 | 0.009% | 0.00% | 210.198 |
| alt | node | 238.3649 | -362.123 | 0.821 | 0.995146 | **1.622%** | 2.23% | 241.027 |
| alt | cell | 240.9251 | -205.241 | 0.332 | 0.997528 | **0.565%** | 0.89% | 242.000 |
| alt | edge | 242.3157 | +4.486 | 0.001 | 0.999964 | 0.009% | 0.00% | 242.313 |

Both defect families land inside the frozen 5% of the edge limit on both footings, with
leave-one-out spreads inside the frozen 10%. The residual ordering `T_node < T_cell <
T_edge` is monotone in `lambda_0` (3.40 and 1.19 tau below the edge limit canonical) — a
subleading defect-amplitude correction, reported in section 5, not an inconsistency.

**R4 discrimination — PASS.** The identical procedure with p = 1/2: node T = 224.3594
(+6.745%, outside 5%) and cell T = 218.9232 (+4.159%, inside) canonical; 258.6385 /
252.3719 alt, same percentages. The node family excludes p = 1/2 on both footings, as
frozen. (The cell family alone would not discriminate — DEPARTURES D9.)

**R5 universal amplitude — PASS.** With p = 1 and the derived tie `A_node = A`,
`A_cell = A/2`, a single (T, A) fit to the six node+cell points at the three finest rungs
gives T = 207.898 (1.087% below the edge limit), A = -328.400, rms 0.7545 = **0.090** of
the mean finest-rung R (frozen bound 0.20). The tie's own content, printed as measured
duplicate-abscissa pairs: node@1920 vs cell@960 differ by **-1.1587** tau, node@3840 vs
cell@1920 by **-0.0689** tau. alt: T = 239.6612 (1.087%), A = -378.597, rms 0.870, ties
-1.3358 / -0.0795.

**R6 diagnostic (not a gate).** The all-rung p = 1 fits: node T = 187.509 (rms 11.09), cell
198.713 (6.40), edge 210.311 (0.050). The finest-rung law's per-rung residuals (N = 120 ->
3840) are node +174.47, +58.53, +13.20, +0.33, -0.99, +0.66 and cell +89.34, +27.66, +5.67,
+0.13, -0.40, +0.27. The coarse rungs are not asymptotic; the derivation is a D -> 0 law
and the frozen family test extrapolates from the finest rungs. alt: node 216.155 (12.79),
cell 229.072 (7.38), edge 242.443 (0.058).

## 4. Family independence and tau*

With p_def = 1 derived and fixed, and the amplitude tied by the derived `lambda_0` ratio:

- the p = 1 limits of all three families agree with the edge limit within **1.62%**
  (node), **0.565%** (cell), on both footings — inside the frozen 5%;
- the amplitude tie holds: a single amplitude describes node and cell with rms 9.0% of the
  finest-rung response, and the duplicate-abscissa pairs agree to 1.16 and 0.07 tau;
- the alternative p = 1/2 fails on the node family by 6.7% on both footings;
- the independent N = 7680 check agrees: the p = 1 edge extrapolation from the six-rung
  ladder predicts the STEPCAP run's own linear zero 210.2504 as **210.2510** (3.05e-6
  relative), 9.4x closer than the record's free-p L1 prediction 210.2564 (2.86e-5 off) (C5).

`tau*` is therefore claimed per footing, with the frozen uncertainty rule:

    tau* = 210.1824 +- 5.7172  (canonical, 2.720%)
    tau* = 242.2951 +- 6.5919  (alt,       2.721%)

The spread's 14 members are the two published edge limits (L1 and Richardson), the three
p = 1 fits, and the nine leave-one-out values. The half-width is the node family's
leave-one-out low value (204.47); no member lies outside 2.72%.

## 5. The residual (named, not used to move the word)

The derivation gives the exponent and the amplitude's structure, **not** the finite-D
response function `F(D)` in `R_f(D) = lambda_0 F(D)`. The residual is measured:

- the local exponent in D rises 0.27 -> 0.93 (node) over the ladder and has not saturated;
- the all-rung p = 1 fits are biased low by up to 11% (R6), and the coarse-rung residuals
  are large (up to +174 tau at N = 120);
- the direct defect-amplitude sweep at fixed N (section 6) shows the response is
  **sublinear** in lambda_0 at coarse resolution: the local exponent in lambda_0 is 0.719
  at the largest amplitude, 0.869, 0.934, and **0.967** at the smallest (lambda_0 = D/16).

All three are the same statement: the defect at N = 120 is 83% of the baryon mass, so the
linear response of the derivation is only the D -> 0 limit, and the ladder reaches
p_loc = 0.93-0.97 at its finest rung rather than 1. The extrapolated limits (R3/R5) are
stable under leave-one-out (0.9-2.2%) and agree with the edge family, which is what the
frozen 5% test asks. The missing piece for a *per-rung* prediction is the nonlinear
response function F(D); it is not derived here and is named as the remaining open analysis.

## 6. The defect-amplitude sweep at fixed N (AUX, declared check)

14 runs at N = 480 (7 amplitudes x 2 footings), frozen engine, labels
`lambda_i = lambda_0 + i(100 - lambda_0)/(N - 1)`, `lambda_0` in {0, D/16, D/8, D/4, D/2,
3D/4, D}. Endpoints are bit-identical to the stored families: `lambda_0 = 0` gives
210.868523268386 = stored edge N = 480; `lambda_0 = D` gives 154.53799944195873 = stored
node N = 480. The response `delta_tau = tau(lambda_0=0) - tau(lambda_0)`, canonical:

| lambda_0 | delta_tau | delta/lambda_0 | local exponent |
|---|---|---|---|
| D/16 = 0.01302 | 4.880 | 374.79 | — |
| D/8 = 0.02604 | 9.540 | 366.33 | 0.9671 |
| D/4 = 0.05208 | 18.222 | 349.85 | 0.9336 |
| D/2 = 0.10417 | 33.282 | 319.51 | 0.8691 |
| 3D/4 = 0.15625 | 45.800 | 293.12 | 0.7874 |
| D = 0.20833 | 56.331 | 270.39 | 0.7194 |

alt: 5.626 / 10.998 / 21.007 / 38.369 / 52.800 / 64.940, delta/lambda_0 432.09 -> 311.71,
same local exponents to 4 dp. The one-parameter law through the origin gives
`delta = 287.2 lambda_0` (canonical; max residual 3.51 tau) and `331.1 lambda_0` (alt;
4.05). The exponent in lambda_0 converges to 1 as lambda_0 -> 0 (0.967 at the smallest
amplitude), which is the derivation's first-order claim measured directly; the
D-dependence of the coefficient is the residual of section 5. This sweep enters no fit and
no gate (DEPARTURES D3).

## 7. Twins and controls (`twins/qw5_td_twins.out`)

**Twins — 4/4 FAIL on content, as required.**

- **TW1 fitted exponent** (the task's named twin): the record's free-p L1 route gives
  p = 0.130 (node) / 0.260 (cell), T = 347.96 / 244.96, 65.6% / 16.6% above the edge limit,
  LOO spread 1464% / 33% — 0/4 cells inside 5% and stable. It does **not** reproduce the
  family-independence verdict: the fitted route is the failure mode this lane replaces.
- **TW2 wrong edge assignment** (defect at the outer boundary): predicted node:cell ratio
  0:1 against the measured 1.9435 .. 1.9910 (100% error at every rung), and the predicted
  "node folds last" order is refuted (node folds first at every rung).
- **TW3 total-charge assignment**: node and cell carry the same total charge (100), so this
  twin predicts R_node = R_cell; measured 1.489 .. 1.946, refuted in 12/12 cells.
- **TW4 marginal fold / cusp claim p = 1/2**: T_node 224.36 (+6.745%) outside 5% on both
  footings; alpha measured 0.9985 .. 0.9990 against the twin's 0.5.

**Controls — 5/5 PASS.**

- **C1 ladder reproduction**: the committed table reproduces from the JSON (worst 4.95e-05,
  the capture's 4-dp rounding), and the predecessor's L1 rule reproduces the edge limit
  exactly: T = 210.182385052 (published 210.182385052), A = 2.439053, p = 0.8050,
  R^2 = 0.9995812; alt 242.295076723 / 2.811213 / 0.8050 / 0.9995823.
- **C2 alpha reproduction**: the published window rule gives alpha = 0.999677 at node
  N = 240 with R^2 = 1.0000000, and `|alpha - 1| <= 6.21e-4` over all 36 cells.
- **C3 chord identity**: exact to O(Dlam^2), residual falling as Dlam^2 (50-digit
  arithmetic), finest 4.04e-7 relative.
- **C4 matched-time arithmetic**: delta_J(edge) = 0 exactly; ratio(cell/node) x
  ratio(node/cell) - 1 = 1.1e-16; worst |ratio(cell/node) - 0.5| = 0.0145 (R1's band
  mirror 0.026).
- **C5 N = 7680**: the p = 1 edge law predicts 210.2510 against the run's own 210.2504
  (3.05e-6), vs 2.86e-5 for the record's free-p law.

Two control thresholds were mis-set on the first pass and corrected before the final
capture (C3's order test, C4's band); declared in DEPARTURES D2, no number moved.

## 8. What the numbers support

- **DERIVED:** `p_def = 1` for the inner-edge label defect in `tau_fold = tau* + A_def
  D^p_def`, from (i) the defect's first order in `lambda_0` (three channels, each O(D); the
  mass channel cancels against the carrier force at the innermost shell exactly to first
  order, verified symbolically) and (ii) the simple fold zero (alpha -> 1, finite closing
  rate, measured in all 36 cells), giving `delta_tau_f = -delta_J/c = O(D)`. Closed-form
  amplitude structure `A_def = c_0 (1/c)[J_{,lambda} + dynamical functional]`.
- **MEASURED:** the defect's first order in lambda_0 — matched-time ratio
  1.9435 .. 1.9910 against 2 (p = 1), 1.414 (p = 1/2) and 4 (p = 2); the lambda_0 sweep
  exponent 0.967 at the smallest amplitude; the chord share 1.6% and the dynamical share
  98.4% of the amplitude.
- **PASS (frozen 5%, both footings):** family independence of `tau*` with p = 1 fixed
  (node 1.622%, cell 0.565% below the edge limit; LOO 0.9-2.2%; a single tied amplitude
  describes both families at rms 0.09 of the response; the p = 1/2 alternative fails by
  6.7% on node).
- **CLAIMED:** `tau* = 210.1824 +- 5.7172` canonical, `242.2951 +- 6.5919` alt (2.72%),
  family-independent within the frozen 5%.
- **OPEN (named, not used):** the finite-D (nonlinear) defect response function `F(D)` —
  the piece that would convert the D -> 0 law into a per-rung prediction; the ladder's
  local exponent in D reaches 0.93-0.97, not 1, at N = 3840.
- **NOT EVALUATED:** G0b, D_3, 5.41, L*, kappa, the carrier, any gate word.

## 9. Fixed hypotheses attached to every number

The frozen QW4_FORMATION model (its FROZEN_CRITERIA sections 5-7), benchmark mu = 198/Mpc
(MKV1 CONDITIONAL), RGK1 LMG = 10.75, ZG = 0.3, variant c, family E1 (the QW4_FORMATION R1
config), lam_max = 100, BC1/BC2 closures, velocity-Verlet with the frozen dt rules,
N_x = 481, step cap 200000, wall cap 600 s, no random draws, no network, python 3.13.9,
numpy 1.26.4, scipy 1.14.1, sympy 1.13.1, mpmath 50-digit for C3. `D = 100/N`.
`lambda_0` = node D, cell D/2, edge 0. Footings never pooled; the alt footing differs only
through eta, x_ta and a0. tau* and all times are in units of the dimensionless tau. The
stored ladder is the committed QW5_FORMATION_TAU data; the only new dynamics is the
declared AUX sweep (section 6), which enters no fit and no gate.

## 10. Files and how to rerun

From this folder (`qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT`):

```
python3 -B qw5_td_derive.py                             > qw5_td_derive.out   # the derivation + symbolic checks
python3 -B qw5_td_test.py                               > qw5_td_test.out     # R1-R6 + verdict + the results JSON
python3 -B qw5_td_aux.py                                > qw5_td_aux.out      # AUX sweep, ~104 s
python3 -B twins/run_all.py                             > twins/qw5_td_twins.out   # TW1-TW4 + C1-C5
```

- `FROZEN_CRITERIA.md` — the frozen criteria (unmodified).
- `qw5_td_core.py` — read-only loaders, fold-geometry measurement (alpha, c, J profile),
  matched-time delta_J, fixed-p and free-p fits, the AUX `SweepEngine`.
- `qw5_td_derive.py` — the derivation (D1-D5), the sympy checks S1-S3, the measured fold
  geometry and amplitude decomposition.
- `qw5_td_test.py` — R1-R6, the verdict, the tau* uncertainty; writes
  `QW5_TAU_DEFECT_results.json`.
- `qw5_td_aux.py` — the declared fixed-N defect-amplitude sweep; writes
  `qw5_td_aux_results.json`.
- `twins/TW1-TW4` + `twins/controls/C1-C5`, `twins/run_all.py`.
- Captures: `qw5_td_derive.out`, `qw5_td_test.out`, `qw5_td_aux.out`,
  `twins/qw5_td_twins.out`.
- `_scratch/` holds the untracked probes (`probe_fold.py`, `probe_curve.py`,
  `probe_dj.py`), as found.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
