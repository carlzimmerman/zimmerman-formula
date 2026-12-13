# QW5_FORMATION_TAU — REPORT

Lane qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU, wave 2026-12-12.
Criteria commit 8595b59060 (FROZEN_CRITERIA.md, committed alone). Information only;
adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, judged separately at
every fit and every number below.

## 0. Word

**OPEN (exact missing step).**

The fold-tracking measure and the continuum inner boundary are delivered and the fold
time of the edge family converges cleanly on both footings (law, value, uncertainty
below). `tau*` itself is **not** established, because the frozen definition (D4) requires
the limit to be **independent of the label family** and the node and cell families do not
admit an accepted finite limit on the frozen ladder. The exact missing step is named in
section 9; the numbers that block it are printed there.

| footing | edge-family limit T (L1) | sigma | L1 law | R^2 | L2 (Richardson) T |
|---|---|---|---|---|---|
| canonical | 210.1824 | +- 0.2422 (0.12%) | T + 2.4391 D^0.8050 | 0.999581 | 210.3106 |
| alt | 242.2951 | +- 0.2792 (0.12%) | T + 2.8112 D^0.8050 | 0.999582 | 242.4428 |

These are **edge-family limits, not `tau*`**. The word would be TAU* SCIENTIFIC only if the
node, cell and edge limits were all accepted and agreed within 5% (section 4 of the
criteria); they do not (section 6 below).

## 1. The measure: what is tracked, and why it is convention-free

**D1.** At time tau the shell i (i = 0..N-1) carries label lambda_i and sits at X_i. The
piecewise-linear charge-label map lambda -> X has Jacobian
`J_i = (X_{i+1} - X_i)/(lambda_{i+1} - lambda_i)` on the label cell [lambda_i, lambda_{i+1}],
and `J_min = min_i J_i`. The matter density is proportional to `1/(x^2 J)`, so **J_min = 0 is
a caustic of the matter flow**, not a property of any label grid. The **first time** J_min is
attained along the flow is the fold time.

**D2.** The physical content of the discrete reduction is the map, not the N labels at which
it is sampled. Three relabeling families sample the *same* initial condition
`X(lambda,0) = (a^3 + (R0^3 - a^3) lambda/lambda_max)^(1/3)`, a = R0/2, lambda_max = 100:

- **node** (the record's own): lambda_i = (i+1) D, innermost label D — the innermost shell's
  own charge is already enclosed at its own position, an O(D) half-cell error;
- **cell**: lambda_i = (i+1/2) D;
- **edge** (new here): lambda_i = i D, D = 100/(N-1), innermost label **exactly 0** — the free
  surface of the hollow core carries no shell charge and encloses 0, exactly as the continuum
  initial condition Q(inner edge) = 0 requires.

**D3.** tau_fold(N; family) is the linear-interpolated **first downward zero** of J_min(tau),
bracketed between the last step with J_min > 0 and the first with J_min <= 0 (the frozen
SHELL_CROSSING monitor fires on the first non-positive position difference). The raw stop
time is reported too; it reproduces G0.

**D4.** `tau* = lim_{D->0} tau_fold(N; family)`, D = 100/N, required to exist **and to be
independent of the family**. This is the claim the lane tests, not an assumption.

**D5.** The direct derivative test: at fixed tau the inner-edge Jacobian is dX/dlambda at
lambda = 0 from a least-squares cubic through the first min(6,N) shells; for the edge family
the inner shell is at lambda = 0 and the cubic is a genuine interpolant (no extrapolation),
for node and cell it extrapolates below lambda_0 = D or D/2.

## 2. The instrument (G0)

The engine is the frozen QW4_FORMATION `fc.Engine` imported **read-only**
(`sys.dont_write_bytecode`), anchored by sha256 before and after every section:
`formation_core.py 32ec3dd762ac83f1`, `qw5_cont_core.py 268cfe1fd883a7d4`,
`QW4_FROZEN_CRITERIA.md 46ab93d7747ca4d9`, `QW5_CONT_FROZEN_CRITERIA.md 26a85703f765d803`
— all unchanged before and after the ladder run, and the analysis capture's own anchor set
(QW4 sources, `formation_core.py` / `qw4_formation.py` / `FROZEN_CRITERIA.md`) is likewise
unchanged. Only the label array in `reset()`
is re-implemented; SplitSolver, monitors, dt rules, step cap and tolerances are the frozen
ones.

- **G0 PASS.** Node/canonical raw stop times vs QW5_FORMATION_CONT's published five:
  max relative deviation **2.62e-07** (N=120: 119.484069 vs 119.4841; N=240: 134.419903 vs
  134.4199; N=480: 154.537999 vs 154.5380; N=960: 174.383533 vs 174.3835; N=1920:
  189.424343 vs 189.4243). The table is published to 4 dp, so this is the rounding floor.
  **Supplementary, full precision:** against the predecessor's own stored ladder
  (`../QW5_FORMATION_CONT/QW5_FORMATION_CONT_results.json`, section crossing, data.ladder)
  the deviation is **0.0 at all five points, bit-identical** (119.4840687539205 /
  134.41990283016955 / 154.53799944195873 / 174.38353258393306 / 189.42434298098794).
- **C4 PASS**: node-family LadderEngine vs the frozen `qc.AuditEngine`, max|dX| = max|dV| =
  |dtau| = 0 over 200 production steps.
- **C2 PASS**: the seven frozen QW4_FORMATION stops at N=240 reproduced 7/7, max relative
  deviation 3.14e-07 (R1 134.419903, R2 154.955766, R3 75.363020, R4 133.115012,
  R5 53.283617, R6 323.503808, R7 194.726195), all SHELL_CROSSING.
- **C1 PASS**: the analytic tracker returns tau_f = 3.700000000000 to 0.0 relative on all
  18 (profile x family x N) cases — the zero-tracking rule itself is convention-free.
- **C3 PASS**: the D5 cubic derivative returns b = 0.042 to <= 9.97e-13 relative on all
  three families at N=480.

A note on the rescued capture (`qw5_tau_ladder_prefx.out`, committed at fc15888157): it was
produced by a pre-fix revision of `qw5_tau_core.py` whose node labels were **not** bit-exact
to the frozen engine (N=120 gave 119.4843614 / 3431 steps instead of 119.4840688 / 3433),
and its G0 therefore failed at 2.19e-06. The ladder was **re-run in full** with the current
(bit-exact) core; every cell- and edge-family value is unchanged to 4 dp, the node values
move by <= 2.9e-04. See DEPARTURES.md item 1.

## 3. The ladder (D3)

tau_fold, interpolated first downward zero of min_lambda J, N_x = 481
(`qw5_tau_ladder.out`, 39 runs, wall 298.1 s, peak RSS 74.6 MB):

| foot | family | N=120 | N=240 | N=480 | N=960 | N=1920 | N=3840 |
|---|---|---|---|---|---|---|---|
| canonical | node | 119.4841 | 134.4199 | 154.5380 | 174.3835 | 189.4243 | 199.2534 |
| canonical | cell | 149.9754 | 162.4787 | 177.5799 | 190.5830 | 199.3223 | 204.6246 |
| canonical | edge | 212.2940 | 211.3732 | 210.8685 | 210.6054 | 210.4041 | 210.3010 |
| alt | node | 137.7405 | 154.9558 | 178.1464 | 201.0240 | 218.3636 | 229.6951 |
| alt | cell | 172.8883 | 187.3012 | 204.7092 | 219.6995 | 229.7746 | 235.8876 |
| alt | edge | 244.7288 | 243.6677 | 243.0859 | 242.7826 | 242.5506 | 242.4317 |

Increments per doubling (N=120 -> 3840):

- canonical node: +14.94 +20.12 +19.85 +15.04 +9.83 (non-monotone, no approach to zero);
- canonical cell: +12.50 +15.10 +13.00 +8.74 +5.30;
- canonical edge: **-0.92 -0.50 -0.26 -0.20 -0.10** (monotone decreasing, shrinking);
- alt node: +17.22 +23.19 +22.88 +17.34 +11.33; alt cell: +14.41 +17.41 +14.99 +10.08 +6.11;
- alt edge: **-1.06 -0.58 -0.30 -0.23 -0.12**.

The edge sequence is monotone **decreasing** and bounded below (the only family whose
increments shrink toward zero from the first rung); the node and cell sequences rise by
~10-23 per doubling and have not converged at N=3840.

**Extra one-point check (edge, canonical, N=7680; NOT a fit point).** The run stops at the
**STEPCAP** of 200000 steps at tau = 210.2490 with J_min = +2.013e-05 > 0 — it never reaches
its fold. Extrapolating its own linear J_min(tau) over the last 2000 steps gives a zero at
**210.2504**; the L1 law fitted to the six ladder points alone predicts **210.2564** at
D = 100/7680. Agreement **2.9e-05 relative**, from a fit the extra run did not enter. This
is the strongest single support for the finite limit and for the law.

## 4. The convergence laws (L1 primary; D = 100/N)

`qw5_tau_analyze.out`, six ladder points per family and footing, R^2 in tau-space.

| foot | family | L1: T | A | p | R^2 | L2: T | L4: T | L3: q | L3 R^2 | LOO T range | accepted |
|---|---|---|---|---|---|---|---|---|---|---|---|
| canonical | node | 347.96 | -235.84 | +0.130 | 0.99455 | 187.51 | 193.52 | +0.1528 | 0.9716 | 249.8..5343.7 | **no** |
| canonical | cell | 244.96 | -100.79 | +0.260 | 0.99488 | 198.71 | 199.90 | +0.0922 | 0.9610 | 222.0..302.7 | **no** |
| canonical | edge | **210.1824** | +2.4391 | **+0.8050** | **0.999581** | 210.3106 | 210.6931 | **-0.0026** | 0.8729 | 210.14..210.21 | **yes** |
| alt | node | 401.12 | -271.86 | +0.130 | 0.99454 | 216.15 | 223.09 | +0.1528 | 0.9716 | 287.9..6159.9 | **no** |
| alt | cell | 282.39 | -116.19 | +0.260 | 0.99488 | 229.07 | 230.44 | +0.0922 | 0.9611 | 255.9..349.0 | **no** |
| alt | edge | **242.2951** | +2.8112 | **+0.8050** | **0.999582** | 242.4428 | 242.8835 | **-0.0026** | 0.8729 | 242.25..242.33 | **yes** |

Reading of the four laws, per the frozen definitions:

- **L1 (finite power law, primary).** The edge family gives a clean finite limit on both
  footings with the *same* exponent p = +0.8050 (the two footings differ only by the
  R0/eta scale, so this is a property of the dimensionless system). R^2 = 0.99958.
- **L2 (Richardson, first order).** Edge: 210.3106 and 242.4428, i.e. **+0.061%** above L1
  on both footings — within the frozen 25% tolerance, and an independent confirmation of the
  same limit.
- **L3 (divergent power law, the predecessor's law).** Edge: q = **-0.0026**, i.e. the
  divergent law is *not* what the edge sequence follows (a negative exponent is a
  convergence, not a divergence). Node: q = **+0.1528** (R^2 0.9716) and cell q = **+0.0922**,
  the record's divergent shape.
- **L4 (marginally finite).** R^2 = 0.0327 / 0.1858 / 0.2373 — the wrong law for every
  family, reported because it is frozen.

## 5. `tau*` per footing, with uncertainty — and why it is not called `tau*`

The frozen uncertainty rule takes the half-width of the full spread of {L1 T, L2 T, the six
leave-one-out T's, the three families' accepted T's, and the two N_x control values of G3}
about the accepted central value. Only one family has an accepted limit, so the set is the
edge family's:

- **canonical:** T = 210.1824, sigma = **0.2422** (0.12%), spread set 210.140 .. 210.625
  (6 LOO 210.14..210.21, L2 210.3106, G3 values 210.6054 / 210.6247).
- **alt:** T = 242.2951, sigma = **0.2792** (0.12%), spread set 242.247 .. 242.805.

Both are quoted as the **edge-family limit**, not as `tau*`: the frozen word requires the
three families' accepted limits to agree within 5%, and there are no node or cell limits to
compare against (section 6). The uncertainty is small because the edge family's own
finite-D dependence is small and clean; it is not a claim of family independence.

## 6. Where the family-independence test stops (the blocking numbers)

**G1/G2 first: the fold condition itself is not in doubt.** All 38 fit runs (36 ladder +
2 G3 control runs) stop at SHELL_CROSSING with min_lambda J crossing zero downward inside
one step, always at the **inner pair (0,1)**: e.g. node/canonical N=3840 J_prev = +1.037e-10,
J_end = -4.693e-11; cell N=3840 +2.292e-11 -> -1.255e-10; edge N=3840 +1.211e-10 ->
-2.510e-11 (contact radii 138.39 / 140.52 / 142.76). 0 violations, 0 exclusions (G1, G2
PASS). The extra N=7680 run is the only non-SHELL_CROSSING run in the store; it is not a fit
point by definition (criteria section 4) and is reported separately.

**The node and cell families admit no accepted finite limit.** Under the frozen acceptance
rule (a) p > 0 and (b) R^2 >= 0.99 both **hold** for them — the failure is (c), stability:

- node/canonical: L1 T = 347.96 with leave-one-out T spanning **249.8 .. 5343.7**, a spread
  of **1464%** (limit 10%); L2's T = 187.51 differs from L1's by 46% (limit 25%).
- node/alt: T = 401.12, LOO 287.9 .. 6159.9, spread 1464%, L2 216.15 (46% away).
- cell/canonical: T = 244.96, LOO 222.0 .. 302.7, spread **33%**; L2 198.71 (19% away, inside
  the 25% tolerance but LOO unstable).
- cell/alt: T = 282.39, LOO 255.9 .. 349.0, spread 33%.

The per-rung leave-one-out values (canonical footing; each column = the rung that was
**dropped** before refitting L1) show what the instability is:

| dropped rung | 120 | 240 | 480 | 960 | 1920 | 3840 |
|---|---|---|---|---|---|---|
| node T | 249.77 | 320.44 | 323.24 | 413.89 | 351.87 | **5343.66** |
| cell T | 221.99 | 236.76 | 242.69 | 253.73 | 243.92 | **302.72** |
| edge T | 210.14 | 210.17 | 210.18 | 210.18 | 210.19 | 210.21 |

Dropping the finest rung moves the node limit by a factor **15.4**; dropping any rung moves
the edge limit by at most **0.02%**. The node and cell sequences are controlled by the finest
rung they have and by nothing else — which is the signature of an unresolved slow approach,
not of a measured limit.

**Why T is not determined for these two families** (the degeneracy is explicit): with p
small, D^p spans a narrow range over the ladder and T and A are nearly collinear. The
least-squares profile of the node/canonical sequence is

| p | 0.05 | 0.10 | 0.13 | 0.20 | 0.30 | 0.50 |
|---|---|---|---|---|---|---|
| T | 644.0 | 403.5 | 348.0 | 283.2 | 243.2 | 211.2 |
| R^2 | 0.99277 | 0.99429 | 0.99455 | 0.99324 | 0.98694 | 0.96070 |

R^2 varies by less than 0.008 while T varies by a factor 3: the data do not fix p, so they do
not fix T. The fitted node law is moreover internally inconsistent with the measured
increments — it predicts tau(7680) = 213.9, i.e. an increment of +14.6 after the observed
+9.83 at the last doubling — which is exactly what the leave-one-out test catches.

**Even at face value the three families do not agree.** Taking the L1 numbers as if they were
limits: node 347.96 / cell 244.96 / edge 210.18 gives max/min = **1.66** on the canonical
footing (401.12 / 282.39 / 242.30 = 1.66 on alt), far outside the frozen 5%. The OPEN verdict
therefore does not depend on how one reads "accepted limit" in section 4 — it holds for the
strict reading (no limit at all for node and cell; section 4: "If one family has no accepted
limit, the cure is not established") and for the loose one (limits exist but disagree).

**D5 (the direct derivative test) says the same thing independently.** The inner-edge
derivative at fixed tau converges for the edge family and not for the others:

| tau = 80 | N=120 | N=240 | N=480 | N=960 | N=1920 | N=3840 |
|---|---|---|---|---|---|---|
| canonical edge | 1.40651 | 1.40780 | 1.40848 | 1.40854 | 1.40843 | 1.40834 |
| canonical node | 0.08314 | 0.49041 | 0.91790 | 1.1798 | 1.3042 | 1.3603 |
| canonical cell | 0.87773 | 1.0295 | 1.1962 | 1.3042 | 1.3587 | 1.3847 |

The edge value is stable to 1e-4 from N=960 on (G4: change 1920->3840 = 8.4e-05 <= 960->1920 =
1.1e-04, factor 0.76; alt factor 0.68; **PASS**). The node and cell values at the same fixed
tau are still moving between the last two rungs (+5.61e-02 node, +2.60e-02 cell) — the
continuum derivative at lambda = 0 is a property of the continuum inner boundary, and the O(D)
families approach it only slowly (node at N=3840 is still 0.9% below the edge value). D5b (not
gated) shows the same at tau/tau_fold = 0.25 / 0.50 / 0.75: edge stable across N
(1.5012 / 1.2425 / 0.7096 canonical), node and cell still drifting.

## 7. Gates

| gate | result | measured |
|---|---|---|
| G0 instrument reproduction | **PASS** | max rel dev 2.62e-07 vs the 4-dp table; 0.0 (bit-identical) vs the predecessor's stored ladder |
| G1 the fold is a fold | **PASS** | 0 violations over 38 fit runs; J_min straddles zero at pair (0,1) in every run |
| G2 no foreign stop | **PASS** | 0 exclusions from the fit set; the extra N=7680 check is not a fit point |
| G3 field-resolution control | **PASS** | canonical 210.6054 (481) vs 210.6247 (961), rel 9.20e-05; alt 242.7826 vs 242.8049, rel 9.19e-05 |
| G4 fixed-time derivative convergence | **PASS** | canonical 8.45e-05 vs 1.10e-04; alt 6.91e-05 vs 1.01e-04 |
| G5 twins fail / controls pass | **PASS** | 4/4 twins FAIL on content, 4/4 controls PASS |

6/6 checks PASS. The word is OPEN for the D4 reason above — a verdict condition, not a
numbered gate: the gates measure the instrument and the fold; D4 measures whether the
answer is convention-free, and it is not.

## 8. Twins and controls (G5, `twins/qw5_tau_twins.out`)

Twins, each of which must fail on content — all four did:

- **T1 edge-boundary masquerade**: planting the record's O(D) core charge on the edge grid
  (innermost label D) makes the innermost pair **degenerate at the initial condition** (two
  shells, one label, one position), so the frozen monitor fires at steps = 0 and the planted
  fold time is **tau = 0.0000** against the edge value 210.6054 / 242.7826: relative shift
  **1.000** on both footings, rejected by the 5% rule. Non-degenerate cross-check of the same
  planting (the record's own node family at N=960): 174.3835 vs 210.6054, shift **0.172** —
  also rejected. The inner boundary is doing everything, not nothing.
- **T2 finite-limit masquerade**: the frozen acceptance rule **rejects** the node sequence's
  L1 claim on both footings (claimed T = 347.96 / 401.12, p = +0.130, R^2 0.9945, LOO spread
  1464%, L2 46% away).
- **T3 fold-sign flip**: tracking max_i J instead of min_i J finds **no zero** in any of the
  three families at N=960 (min over time of the max inner cell Jacobian +4.260e-01 node,
  +2.665e-01 cell, +5.691e-02 edge). The monitor is sign-specific.
- **T4 two-point masquerade**: the cell N=240/960 mean (176.5308 / 203.5003) against the node
  L1 limit (347.9593 / 401.1164) gives max/min **1.9711** — rejected.

Controls, each of which must pass — all four did: C1 (18/18 analytic cases, 0.0 relative,
identical across the three families), C2 (7/7 frozen stops, 3.14e-07), C3 (quadratic-map
derivative, <= 9.97e-13), C4 (bit-identity over 200 steps, 0.0).

## 9. The exact missing step (OPEN)

**The inner-edge defect exponent.** What is missing is a law for the fold-time shift produced
by the O(D) core charge at the inner boundary of the node and cell families,

    tau_fold(node/cell; N) = tau* + A_def D^(p_def),

with **p_def derived** (from the near-fold dynamics / the caustic asymptotics) rather than
fitted. With p_def known the node and cell sequences could be extrapolated with a fixed
exponent and compared against the edge limit, completing D4's family-independence test.
Without it the free-p L1 fit is degenerate in (T, p): a 0.008 change in R^2 moves T by a
factor 3 (section 6), the leave-one-out spread is 1464% (node) and 33% (cell), and the frozen
acceptance rule rejects both. The numbers that block the lane are exactly these:

- node L1 T = 347.96, LOO 249.8..5343.7 (1464%), and the L1 law contradicts the measured
  increments (+14.6 predicted vs +9.83 observed at the last doubling);
- cell L1 T = 244.96, LOO 222.0..302.7 (33%);
- alt footing: node 401.12 (1464%), cell 282.39 (33%);
- L3's global exponents +0.1528 (node) / +0.0922 (cell) with R^2 0.9716 / 0.9610 say the same
  thing from the other side: the O(D) sequences are consistent with the record's divergent
  shape, but their **local** exponent falls (node: 0.170, 0.201, 0.174, 0.119, 0.073 per
  doubling), so neither divergence nor convergence is proved — no limit is *determined*.

**The alternative route is blocked by the instrument, not by choice.** A longer ladder cannot
settle it: the edge family at N=7680 already exhausts the frozen 200000-step cap at
tau = 210.2490 with J_min = +2.01e-05, in the dt-floor grind (its last recorded tau
increments are 1.6e-07, 8.2e-08, 1.1e-07, 0.0 — the final step advances tau by less than one
double-precision ulp at tau ~ 210). The node and cell families cost more steps per unit tau
(127603 and 129892 steps at N=3840 against 125531 for edge, alt footing), so N = 7680 for
them is out of reach of the frozen step cap as well. The missing step is therefore analytic,
not a bigger run.

## 10. The strongest statements the numbers support

- **PROVED (scope: the 38 fit runs of this lane):** the charge-label map's fold condition
  J_min = 0 is attained as the **first** downward zero in every run, at the inner pair (0,1),
  with J_min straddling zero inside one step. The tracked zero is the first fold, not a later
  re-crossing. (G1)
- **PROVED (scope):** the frozen instrument is reproduced exactly — bit-identical node-family
  stop times to the predecessor at all five published rungs, 7/7 frozen stops, C4 = 0.0.
  (G0, C2, C4)
- **PROVED MODULO the L1 law's applicability (scope: the edge family, each footing
  separately):** the fold time with the continuum inner boundary **converges**:
  tau_fold = 210.1824 + 2.4391 D^0.8050 (R^2 0.999581) canonical, 242.2951 + 2.8112 D^0.8050
  (R^2 0.999582) alt, LOO spread 0.0%, Richardson (L2) +0.061% away, divergent law L3
  q = -0.0026 (no divergence), D5's inner-edge derivative converged to 1e-4, and the
  independent N=7680 point lands 2.9e-05 from the law's prediction. **This is a converged
  continuum fold time for one family, with a law and an uncertainty, on both footings.**
- **REFUTED:** "tau* is a converged physical quantity under the record's node-centred labels."
  The node sequence rises 119.48 -> 199.25 over the ladder with no shrinking increment, L1's
  finite limit is rejected by leave-one-out (1464%) and the L1 law contradicts the measured
  increments. (The record's own divergent power law L3 fits with q = +0.1528, R^2 0.9716, but
  its local exponent is falling; the robust statement is "no converged value", not
  "divergence proved".)
- **OPEN (the exact step above):** `tau*` in D4's sense — a **family-independent** continuum
  fold time. The label-map fold time is convergent for the continuum inner boundary and not
  resolved for the two O(D) families, so convention independence is **not** established.
- **NOT EVALUATED:** anything about G0b, D_3, 5.41, L*, or any gate word. This lane measures
  one crossing time in the frozen dimensionless system and nothing else.

## 11. Fixed hypotheses attached to every number

Benchmark mu = 198/Mpc (MKV1 CONDITIONAL), RGK1 LMG = 10.75, ZG = 0.3, variant c, family E1
(the QW4_FORMATION R1 config), lam_max = 100, BC1/BC2 closures, velocity-Verlet with the
frozen dt rules, N_x = 481 unless G3 (961), step cap 200000, wall cap 600 s, no random draws,
no network, python 3.13.9, numpy 1.26.4, scipy 1.14.1. Footings never pooled. The alt footing
differs only through eta, x_ta and a0. D = 100/N. tau* is in units of the dimensionless tau.

## 12. Files and how to rerun

From this folder (`qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU`):

```
python3 -B qw5_tau_ladder.py --plan all --workers 8   > qw5_tau_ladder.out     # 39 runs, ~300 s
python3 -B twins/run_all.py                            > twins/qw5_tau_twins.out
python3 -B qw5_tau_analyze.py                          > qw5_tau_analyze.out  # writes the JSON
```

- `FROZEN_CRITERIA.md` — the frozen criteria (unmodified).
- `qw5_tau_core.py` — the frozen engine with the re-implemented label array; `run_one`,
  `labels_of`, the three families, D5's derivative, sha256 anchors.
- `qw5_tau_ladder.py` — the 39-run ladder; `_scratch/runs/` holds the per-run `.json` + `.npz`
  (untracked), `_scratch/runs_prefx/` the preserved pre-fix store.
- `qw5_tau_analyze.py` — L1-L4, acceptance, convention agreement, G0-G5, D5, uncertainty,
  verdict; writes `QW5_FORMATION_TAU_results.json`.
- `twins/` — T1-T4, `controls/C1-C4`, `run_all.py`, `qw5_tau_twins.json`.
- Captures: `qw5_tau_ladder.out` (ladder, refreshed with the bit-exact core),
  `qw5_tau_ladder_prefx.out` (the rescued pre-fix capture, kept as found),
  `qw5_tau_analyze.out`, `twins/qw5_tau_twins.out`.

Numbers in this report are printed by those captures; the JSON carries the same values with
their fit records.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
