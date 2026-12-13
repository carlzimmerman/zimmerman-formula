# QW4_GRID_RATIONALS — REPORT (wave 2026-12-11)

Carl's decision wave. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. Criteria frozen ALONE first in FROZEN_CRITERIA.md
(commit bb63a7af59), before any script, number, Lean file or build output existed in
this folder. Reproduce everything with `./run_lane.sh` (or the individual commands in
its header); every number below appears in a captured .out file or in
QW4_GRID_RATIONALS_results.json with its source and hypothesis set.

## 1. The question and the verdict

astra_63_push/CHAIN.md step 4: "Replace floating inputs with rational enclosures for the
grid values, NFW log and SI conversion. A file hash alone only identifies the source."
Astra handoff 01_TASKS.md section 2, second bullet: reproduce unheld.py at log10 M_b =
10.75, z = 0.3; enclose source constants, NFW logs, SI conversion and both endpoint
values of the last 4% of R by rationals; certify mode 1 beyond xset and the derivative
sign throughout [0.96R, R]; output all six cases separately; show a planted low muR and
a planted high outer mass jump fail the appropriate premises.

**VERDICT: ENCLOSED — all six cases** (footing {canonical, alt} x variant {c, m, p}),
every input of the 99% acceleration certificate replaced by exact rational enclosures,
every premise decided by exact rational arithmetic with positive slack, both planted
mutants CAUGHT at the frozen premises with the catching numbers printed (section 5).
No honest-run check failed; there was no first kill on real inputs — the only kills
were the two planted ones.

SCOPE OF EVERY VERDICT HERE (kept verbatim in the results json): the 99% floor applies
only for muR >= 200 and the stated force assumptions of astra_63_push/THEORY.md (local
Newtonian spherical extension of DJN1; fixed point baryon mass M; spatially uniform
mu > 0; gamma = 0; no other force or stress; no expansion term; signed constitutive law;
smooth interior fields with one-sided limits at the edges; the fitted enclosed cold
profile read as the actual source on this annulus). It is NEITHER an infall speed NOR an
early-coldness claim at z = 0.3. mu = 198/Mpc is MKV1's CONDITIONAL constant-stiffness
benchmark, not a measurement at z = 0.3; a time-varying branch can evade this numerical
bound. R denotes the grid's turnaround scale, with no assumption that a material shell
turns there.

## 2. Method (stated as frozen in FROZEN_CRITERIA.md sec 4)

Exact rational arithmetic throughout (Python fractions.Fraction). NO floating point
enters any proved inequality; floats appear only in verification-only cross-checks
(K12/V block, quarantined and labelled).

- Grid values: each stored float64 is converted to its EXACT bit-pattern rational
  (zero-width enclosure); a second ROBUSTNESS pass outward-rounds every grid input to
  12 significant decimal digits and re-runs all checks — containment asserted in-script.
  All six cases pass BOTH passes.
- NFW logs: m_nfw(y) = ln(1+y) - y/(1+y) at y = x/xs for x in {(4/5) xta, (24/25) xta,
  xta}, enclosed by dyadic argument reduction + the artanh series with PROVEN rational
  truncation tails driven below 2^-120 per call (measured per-call widths <= 7.5e-37;
  largest composite interval width over all six cases and all quantities: 1.3e-34).
  m_nfw is increasing on y >= 0 (derivative y/(1+y)^2, rational and exact), so interval
  arguments are enclosed endpoint-wise.
- SI conversion: MPC = 3.0857e22 m frozen as the EXACT decimal rational 30857*10^18 m.
  The float64 literal deviates from it by 2.62144e5 m (= 2^18 m, <= half-ulp 2^21 m);
  relative impact on b: 8.5e-18 — immaterial against every threshold slack (V4).
- Benchmark: b = 198 R with R = xta * rM / MPC in Mpc, mu = 198/Mpc (MKV1 conditional
  benchmark). R and b are products/quotients of exact rationals: ZERO-WIDTH enclosures —
  the muR premise is decided by pure exact arithmetic with no transcendental uncertainty.
- Retention term: cosh(b/25) by the power series with geometric tail bound; e^-z by
  reciprocal monotonicity. Endpoints of the last 4% of R: B = T(0.96R) and T(R) (plus
  A = T(0.8R) for the prior-export cross-check) propagated through the mode-1 branch
  M3 = Cin + t (X m_nfw(x/xs)/mt - CRs), which K1/K2 certify governs the whole annulus
  and the 0.8R point (min(x, xta) = x there).
- Derivative sign on [0.96R, R]: dM3/dx = (t X/(xs mt)) g(y), g(y) = y/(1+y)^2,
  y = x/xs in [(24/25) xta/xs, xta/xs]. y >= 1 certified exactly on the annulus (y_lo
  ~ 25), where g is DECREASING (g' = (1-y)/(1+y)^3 <= 0), so the certified pointwise
  lower bound is L = [lo(t) lo(X)/(hi(xs) hi(mt))] * g(hi(y)), evaluated at exact
  rational corners (all factors positive by K3). L > 0 per case: 0.1978 to 0.2249
  (table below). The discrete shadow the certificate consumes (hmin: q <= Q on the
  annulus) is 0 <= T(R) - T(0.96R), checked in K9.
- Conclusion f: f = 1 - h/(T (1 - h/x^2)) with h = (T-B) + q/((24/25) cosh(b/25));
  on the certified domain (h >= 0, h < x^2, T > 0 — K10) f is minimized at the box
  corner (h max, T min, x min) by monotonicity in each argument; the independent-box
  evaluation is a valid conservative lower bound (widths ~1e-34 vs margins ~1e-3).

## 3. Six cases, separately (never pooled)

Node: rgk1_layout.npz (pin 2b49fa87e9, sha256[0:16] 6865f23dafcf5387), LMG[75] == 10.75
exactly, ZG[6] == 0.3 (|ZG-0.3| <= 1e-12, unheld.py's own selector); bin k = 1, tenths
sum 10, shell_edges[-1] = 0.8 <= 0.8, donor_edges[0] = 1 (structural asserts replicated
from unheld.py). Full per-check lines (measured value and threshold stated separately,
PASS/FAIL, both passes) are in certify_six_cases.out; machine-readable copies with
outward 60-digit decimal bounds in QW4_GRID_RATIONALS_results.json. Headline values
(point pass; robust pass agrees on every check):

| case | R/Mpc | b=198R | x=xta | A=T(.8R) | B=T(.96R) | T(R) | q=B-1 | T-B | h | L | f_worst | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| c\|canonical | 1.026156 | 203.1789 | 112.12474 | 114.45195 | 118.95497 | 119.97225 | 117.95497 | 1.017278 | 1.089872 | 0.222590 | 0.990914848 | ENCLOSED |
| m\|canonical | 1.026156 | 203.1789 | 112.12474 | 114.50640 | 118.96500 | 119.97225 | 117.96500 | 1.007245 | 1.079845 | 0.220394 | 0.990998438 | ENCLOSED |
| p\|canonical | 1.026156 | 203.1789 | 112.12474 | 114.39461 | 118.94440 | 119.97225 | 117.94440 | 1.027846 | 1.100432 | 0.224902 | 0.990826805 | ENCLOSED |
| c\|alt | 1.026252 | 203.1979 | 123.27272 | 114.57208 | 119.00439 | 120.00570 | 118.00439 | 1.001306 | 1.073875 | 0.199281 | 0.991050836 | ENCLOSED |
| m\|alt | 1.026252 | 203.1979 | 123.27272 | 114.61149 | 119.01166 | 120.00570 | 118.01166 | 0.994044 | 1.066617 | 0.197836 | 0.991111325 | ENCLOSED |
| p\|alt | 1.026252 | 203.1979 | 123.27272 | 114.53336 | 118.99726 | 120.00570 | 117.99726 | 1.008442 | 1.081006 | 0.200701 | 0.990991401 | ENCLOSED |

Thresholds and worst slack per check across the six cases (thresholds frozen from
Unheld.lean / unheld.py / THEORY.md, never re-picked):

| check | premise (Lean hypothesis) | threshold | worst measured across cases | worst slack |
|---|---|---|---|---|
| K1 | mode == 1 (exact) | 1 | 1 (all six) | n/a (equality) |
| K2 | mode 1 beyond xset on the annulus and at 0.8R | xset < (24/25) xta | hi(xset) <= 10.673 vs lo((24/25) xta) >= 107.640 | +97.92 (p\|canonical) |
| K3 | positivity of derivative-sign ingredients | X, xs, mt, t > 0 | min lo = 1.0334 (alt m t) | >= 1.033 |
| K4 | derivative sign on [0.96R, R] | L > 0 | min L = 0.197836 (m\|alt) | >= 0.1978 |
| K5 | x >= 112 (hx) | 112 | min x = 112.12474 | +0.12474 |
| K6 | muR >= 200 (hb) | 200 | min b = 203.1789 | +3.1789 |
| K7 | T(R) >= 119 (ht) | 119 | min T(R) = 119.97225 | +0.97225 |
| K8 | q <= 120 (hq); q >= 0 reported | 120 | max q = 118.01166 | +1.9883 |
| K9 | 0 <= T(R)-T(0.96R) <= 104/100 (hmin support + hgap) | [0, 1.04] | gap in [0.994044, 1.027846] | hi: +0.012154; lo: +0.994 |
| K10 | 0 <= h and h < x^2 (\|p\|<1 proxy) | [0, x^2) | max h = 1.100432 vs min x^2 = 12571.96 | +12570.86 |
| K11 | f >= 99/100 (conclusion) | 99/100 | min f_worst = 0.990826805 (p\|canonical) | +8.268e-4 |

The tightest margin anywhere is K11's +8.27e-4 — about 30 orders of magnitude above the
largest enclosure width (1.3e-34). The f column reproduces unheld.py's printed column
and THEORY.md's quoted span 0.990827 to 0.991111 (verification-only V3, max deviation
4.4e-7 including their 6-decimal print rounding). Structural anchor: T(R) = 1 + 2X to
within 1.34e-14 on every case (max over the six), because CR(xta)/X = m_nfw(xta/xs)/mt = 1 by construction —
and the fresh series enclosure of m_nfw(xta/xs) reproduces the stored grid mt to
relative deviation <= 1.9e-16 (V2), so the NFW-log enclosures are anchored to the
record's own definition, not merely to math libraries (V1/C2).

Hypothesis sets behind these numbers, stated once for the table: grid node parameters
at (LMG[75], ZG[6]) of rgk1_layout.npz pin 2b49fa87e9 as evaluated by
rgk1_layout_eval.py's M3/m_nfw definitions; MPC = 3.0857e22 m convention declared in
unheld.py / rgk1_ko2B.py; mu = 198/Mpc benchmark from MKV1 (RESULT.md, closure_2026_12_11);
thresholds hb/hx/ht/hq/hgap and conclusion 99/100 <= f from Astra63.Unheld.snapshot /
inward / retention (Unheld.lean pin fbb4b0d5be); force assumptions from THEORY.md's
Scope paragraph. The two footings enter only through the grid's footing-indexed rM and
are reported separately throughout; a0 values are never mixed or averaged.

## 4. Controls (all PASS)

- C0 — verbatim replay `python3 -B astra_63_push/unheld.py`: exit 0, six-row table
  captured in control_C0_unheld_replay.out (lane note appended after a marked separator;
  the stdout above it is verbatim). Parsed back in-script: 6 rows, every printed f inside
  THEORY.md's quoted span. VERIFIED.
- C1 — `python3 -B qw4_grid_certify.py`: exit 0; six ENCLOSED; both mutants caught
  internally; anchors (sha256[0:16] of the six record sources incl. rgk1_layout.npz,
  rgk1_layout_eval.py, unheld.py, Unheld.lean, compensated_results.json, compensated.json)
  identical before and after the run; peak resident memory 47.1 MiB (ru_maxrss reported
  in bytes on this macOS host; converted). Capture: certify_six_cases.out. PASS.
- C2 — `python3 -B qw4_rational_enclose.py --selftest`: exit 0; 24 checks; enclosures
  agree with math.log/math.cosh/math.exp at sampled rational arguments (magnitude-aware
  tolerance — see DEPARTURES.md D4; an independent 60-digit decimal cross-check showed
  libm's exp(8.127) itself errs by 2.3e-12 while our enclosure contains the true value
  with width 4.7e-37). Capture: control_C2_enclosure_selftest.out. PASS.

## 5. MUTATE — planted inputs, each caught with its number (twins fail on content)

Exit-code semantics (frozen, FROZEN_CRITERIA.md sec 7): a mutant run exits NONZERO
precisely because the planted premise FAILS — that is the evidence the twin fails on
content. Exit 4 would mean the twin PASSED on planted content (criteria wrong; none
occurred — see DEPARTURES.md).

- T1 planted low muR — rM' = rM * 97/100 (exact rational), mutate_T1_low_muR.out:
  the muR >= 200 premise (K6 = hb of Unheld.snapshot) FAILS in ALL SIX cases.
  Catching numbers: b' = 197.08350992252434 (canonical footing, all three variants)
  and b' = 197.1019804236191 (alt footing) against threshold 200 — shortfalls of
  -2.916 and -2.898 respectively. Every other premise still passes under T1 (rM enters
  only through R and b), so the catch is cleanly attributable to the single planted
  premise. The 99% floor's scoping condition muR >= 200 is exactly what a sub-benchmark
  stiffness voids; the run prints PREMISE FAILS (planted) and exits 2.
- T2 planted high outer mass jump — thin shell of mass 1/20 (exact rational, units of M)
  deposited just inside R: T'(R) = T(R) + 1/20, inner endpoint B and all grid parameters
  unchanged, mutate_T2_outer_jump.out: the annulus-increment premise K9 (the discrete
  derivative-sign/budget form the certificate consumes: 0 <= T(R)-T(0.96R) <= 104/100,
  supporting hmin and hgap) FAILS in ALL SIX cases. Catching numbers (planted gap =
  honest gap + 1/20): c|canonical 1.067278332917941..., m|canonical 1.057245375402632...,
  p|canonical 1.077845721243610..., c|alt 1.051306427840829..., m|alt 1.044043937027613...,
  p|alt 1.058442261367679... — every one above the frozen budget 104/100 = 1.04, the
  smallest overshoot being m|alt by +0.004044. The POINTWISE derivative bound K4 stays
  positive under this planting by design (a measure-zero jump does not alter the smooth
  profile's derivative); what catches it is the discrete increment-and-budget check —
  pre-announced in FROZEN_CRITERIA.md sec 7 and recorded in DEPARTURES.md D1, with both
  numbers printed per case. Exit 2, PREMISE FAILS (planted).

MUTATE records: the per-case tables above are reproduced in full inside
certify_six_cases.out (internal mutant runs), mutate_T1_low_muR.out and
mutate_T2_outer_jump.out (standalone runs), and the `mutants` block of
QW4_GRID_RATIONALS_results.json (caught_in_all_six: true for both).

## 6. Lane words and what remains OPEN (named steps for the next wave)

- The rational-enclosure certification of the six grid-input sets ESTABLISHES, at exact
  rational precision and for the stated scope: every hypothesis of the 99% certificate
  (hb, hx, ht, hq, hgap, the monotonicity/derivative-sign support for hmin, and the
  |p|<1 admissibility proxy) holds on the recorded grid values AND on every value within
  12 significant digits of them. Word for this scope: **PROVED** at the numerical
  certificate layer (rerunnable scripts; no Lean axiom dependence claimed here).
- OPEN (Lean instantiation — CHAIN step 4 splice): turning these six rational
  certificates into hypotheses of Astra63.Unheld.snapshot INSIDE Lean (with the standard
  axiom audit) is not done by this lane; the Lean chain exists and compiles in the
  record (check.sh), but the bridge from these enclosures into the proof object belongs
  to the moving-action splice and the next wave. Until then the composition claim is
  **PROVED MODULO Lean instantiation of the six certificates**.
- OPEN (existence / nonvacuity — CHAIN step 5): exhibiting an admissible nonzero
  solution satisfying the same premises, and formation history over a time interval.
  Reproducing a snapshot by initializing on it supplies no formation history.
- OPEN (mu time-dependence): the bound's numerical teeth use MKV1's CONDITIONAL
  constant-stiffness benchmark mu = 198/Mpc; today's or z = 0.3 stiffness is not
  established by an early coldness limit, and a time-varying branch can evade the
  numerical bound.
- OPEN (interpretation and coverage): the fitted enclosed cold profile is READ as the
  actual source on the annulus (THEORY.md scope assumption); a cosmological density
  contrast needs a separate background calculation. This certificate tests ONE mass
  (log10 M_b = 10.75) and ONE redshift (z = 0.3), not the full stacks.
- NOT CLAIMED here: observables/ray predictions (CHAIN step 6), the covariant first
  variation (steps 1-2), gauge questions, or any gate word. Children never write gate
  words for the record; none was written or changed.

## 7. Reproduction

    ./qwen_4_push/AGENTS_2026_12_11/QW4_GRID_RATIONALS/run_lane.sh

runs C0, C2, C1 (six cases + internal mutants), then T1 and T2 standalone, then checks
termination lines and absolute-path hygiene on every deliverable; it prints
QW4_GRID_RATIONALS RUN OK iff every frozen gate holds. Expected exit codes: C0/C1/C2 = 0,
T1/T2 = 2 (PREMISE FAILS as planted). Record-source anchors are re-hashed before and
after every run and must be identical.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
