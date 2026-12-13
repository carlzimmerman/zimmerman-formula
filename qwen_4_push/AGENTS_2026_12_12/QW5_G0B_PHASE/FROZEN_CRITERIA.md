# QW5_G0B_PHASE — frozen criteria (the phase-independent delivery statistic)

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE`, wave 2026-12-12. Committed ALONE
first, before any script, run, number or JSON of this lane exists in this folder. Read with
`qwen_4_push/AGENTS_2026_12_11/BRIEF.md` and
`qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md`. Read-only inputs: the QW5_G0B_SURFACE
folder in full (REPORT, engine, captures), QW5_G0B_POST (the device and the 2400-shell
accounting) and QW4_G0B_FLUX (the frozen `D_3` and the target 1), all pinned in
`SOURCES.md`.

Lane question (QW5_G0B_SURFACE REPORT.md section 10, open step 2, and WAVE5_STATUS.md's
named open item for G0b): **the continuation-derived surface is a single oscillating
caustic shell, so the frozen `z = 0.3` benchmark samples one orbital phase per footing.
Freeze a phase-independent statistic for G0b's signed delivery `D_3`, measure it per
footing against 1, print the phase scatter and the number of independent phases sampled,
and state honestly whether G0b's conclusion (target FAIL / UNCHANGED) survives the
statistic change and with what quantified uncertainty.**

Record inputs this lane reads and never re-derives: at the derived fold surface, the
single-phase benchmark is `D_3 = 0.09353` canonical / `0.00419` alt (SURFACE, direct
`log10 M_b = 10.75`, `z = 0.3`); over `z = 0.20-0.55` at the same mass the same lane
measured `D` in `0.00446-1.03431` (median `0.00809`) canonical and
`0.00402-0.90857` (median `0.00789`) alt; the frozen record benchmark is
`D_3 = 0.08570` / `0.07770` against the target 1 (QW4_G0B_FLUX). Those are inputs and
controls here, never re-measured by assertion.

## 1. What exists, what is missing, and what this lane may not change

QW5_G0B_SURFACE froze and measured the surface: the outermost label-map fold of the
turned-around material, `R_fold(t) = max { R_i : R_i <= R_ta, R_i > 0 }` with
`J_i = (r_{i+1}-r_i)/(X_{i+1}-X_i)` and folds at `J_{i-1} J_i < 0`. That definition is
**inherited verbatim and is not changed here** (section 4 restates it so every number in
this lane carries its own copy of the definition; the restatement must agree line for line
with SURFACE FROZEN_CRITERIA section 2).

What is missing is the **statistic**: `D_3` at one output is one phase of a breathing
surface, and a statement about the delivery of a configuration cannot depend on where the
frozen benchmark's redshift happens to fall in that breath. This lane freezes the
statistic, the window, the sampling, the quadrature, the comparison rule and the words
**before any number of its own exists** — sections 5-9.

This lane may not: change the surface definition, change the device or the arm, re-read
QW4's or QW5_G0B_POST's or QW5_G0B_SURFACE's numbers, regrade G0b, adopt anything, or
write a gate word.

## 2. The choice: an orbital-phase average (option a), and why not a phase-pinned surface (option b)

The task offers two routes: (a) the orbital-phase average of `D` over a full oscillation
window, or (b) a surface pinned to a fixed intrinsic phase. **This lane freezes (a).**
The justification is fixed here, before the numbers:

1. **A pin is a choice among physically equivalent phases, and the value is set by that
   choice.** SURFACE measured the phase range of `D` at this surface to be a factor ~230
   (`0.00446-1.03431` canonical): a statistic pinned to one phase can be made to read
   anything in that range by choosing the pin (pericentre reads high, apocentre reads
   low). A quantity whose value is set by a convention is not an instrument for a target
   test — it is a way of selecting the answer.
2. **An average over complete cycles has no pin and no preferred phase.** Every cycle
   contributes exactly one full oscillation with equal weight; where the window sits in
   phase only decides *which* cycles are complete, and that residual dependence is
   measurable (it is `u2` below) rather than chosen.
3. **The average is the reading most generous to the claim under test.** If the
   phase-averaged delivery is `>= 1` the target is met on average; if it is `<< 1` the
   target fails at every phase that carries weight. The target is a statement about the
   configuration's delivery, not about one instant of its breath.
4. **The pinned readings are not discarded: they are printed as frozen sensitivities**
   (section 5.6, the apocentre and pericentre pins), so the reader sees the full span of
   what a pin could buy, beside the average that the verdict uses.

The cost of (a) is that it needs many complete cycles and a sampling fine enough to
resolve them; the window and cadence of section 5 are chosen to supply both (~15 cycles at
~100 samples per cycle), and the sampling error is measured against the device's own
default cadence rather than assumed small.

## 3. The device and the arm (inherited, unchanged)

The device is `fable52_push/FLD1_fold_reach/fld1_shells.py` at `0d9227c7d5` executed with
CSD1's own text insertions (`closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/
csd1_shells.py` at `c7b3195af1`): `A = 11.3`, `z_i = 10`, scaled grid
`X in [0.03, 15] XM`, `mode = hubble`, `law = on`, `EPS = 1 kpc`, `FW = 1.2`, KDK
leapfrog with the device's adaptive `dt`, `mu_K = 0`.

The arm is QW5_G0B_POST's `MS` (QW5_FORMATION_CONT T2(i)'s device-scale statement),
exactly as SURFACE ran it: **S1** every occurrence of the label charge `MX_i` in the force
and in the wall radius replaced by the position-only enclosed charge `Q_tot(r)` (exact
rank sum); **S2** reflection disabled, a shell at `r < 0` mirrored to `-r` with
`v -> -v`. Stop thresholds unchanged: `r_min < 1e-3` kpc, wall cap 2700 s, step cap 4e6.
Nothing else changes. The arm is `ARM = MS` in the lane engine, which is SURFACE's engine
text plus the phase recorder of section 5 and minus nothing.

**Shell number.** The primary statistic is measured at `N = 2400`, the record's device
scale. A resolution ladder `N in {600, 1200, 4800}` at the same mass and footings is run
as the **resolution systematic** (section 5.5, `u4`); it is reported per rung and is not a
gate.

## 4. The surface (restated; identical to SURFACE FROZEN_CRITERIA section 2)

At every output `t_k`, with shell positions `r_i(t_k)` and the fixed label grid `X_i`:

1. `J_i = (r_{i+1}-r_i)/(X_{i+1}-X_i)`, `i = 0..N-2` — the exact derivative of the
   piecewise-linear label map.
2. A **fold point** is a label `i` (`1 <= i <= N-2`) with `J_{i-1} J_i < 0`; its radius is
   `R_i = r_i`, no interpolation.
3. **Turned-around material**: `r <= R_ta(t_k)`, `R_ta` = the device's own column (max
   radius among shells with `v <= 0`).
4. **The surface**: `R_fold(t_k) = max { R_i : R_i <= R_ta(t_k), R_i > 0 }`; `R_fold = 0`
   (undefined) if the set is empty.
5. **Accounting** (SURFACE section 3, unchanged): `Q(t_k) = sum dM_i` over shells with
   `r_i <= R_fold(t_k)` (the shells at the fold are included — a fold point is a shell on
   the surface); `C_law(R) = mph(R) = R^2 (law_g(G M_b R/(R^2+EPS^2)^{3/2}, a0) -
   G M_b R/(R^2+EPS^2)^{3/2}) / G` with the device's own `law_g`.
6. **The delivery at an output**: `D(t_k) = Q(R_fold(t_k)) / C_law(R_fold(t_k))`,
   defined only where `R_fold > 0` and `C_law > 0`.

## 5. THE STATISTIC (frozen — definition, window, sampling, quadrature)

### 5.1 The statistic

**FROZEN.** The phase-independent delivery is the **mean over complete oscillation cycles
of the per-cycle time average of `D`**:

    D_bar  =  (1 / n_c) * sum_{c=1..n_c}  D_bar_c ,
    D_bar_c = (1/(t_b - t_a)) * Int_{t_a}^{t_b} D(t) dt ,

over the complete cycles `c` of section 5.3, inside the window of section 5.2, sampled as
in 5.4 and integrated by the quadrature of 5.4. Every complete cycle carries equal weight
(one orbit, one vote). The length-weighted variant is printed as a sensitivity, never
substituted.

### 5.2 The window

**FROZEN.** `W = { k : 0.20 <= z_k <= 0.55 }` — the same window SURFACE's committed
diagnostic used, re-frozen here as the instrument's window. Endpoints included. The window
is defined in redshift (cosmic time), so **no phase is chosen**: the phases at which its
edges fall are whatever the run's own clock puts there, and the complete-cycle trimming of
5.3 removes the partial cycles at both edges. At the measured oscillation period (~0.2 Gyr,
SURFACE) the window spans ~3.0 Gyr and holds ~15 cycles.

Pre-declared window sensitivities (printed, never substituted): `[0.50, 0.25]` and
`[0.60, 0.15]`, and the half-period shift of 5.5 `u2`.

### 5.3 The cycles

**FROZEN.** With `M` = the median of `R_fold` over the outputs in `W`:

- an **upward crossing** is a pair of consecutive outputs `(k, k+1)` both in `W` with
  `R_fold(k) < M <= R_fold(k+1)`; its time is `t* = t_k + (M - R_fold(k)) (t_{k+1}-t_k) /
  (R_fold(k+1) - R_fold(k))`;
- a **complete cycle** is a pair of *consecutive* upward crossings `(t*_a, t*_b)` both
  strictly inside the time interval spanned by `W`;
- `n_c` = the number of complete cycles; `P_bar = (t*_last - t*_first)/n_c` is the mean
  cycle length.

This is the standard level-crossing cycle detector: it makes no assumption about the shape
of the oscillation, only that the surface returns across its own median. A cycle boundary
is where the surface passes through the median going outward, so each cycle contains one
full breath (out to the wide branch and back).

### 5.4 Sampling and quadrature

**FROZEN sampling.** The lane's engine writes outputs at `out_dt_gyr = 0.002` Gyr — ten
times the device's default `0.02` Gyr cadence. This changes **no state**: the device's
`dt` rule does not read `out_dt_gyr`, so the step sequence, and therefore the trajectory,
is the device's; only the recording is finer. The equivalence is a control, not an
assumption: C1 requires the null arm (default cadence) to be bit-identical to the
committed stored run, and C1b requires the dense `MS` run to reproduce SURFACE's committed
single-phase `D_3` (`0.09353` / `0.00419`) at `z = 0.3` to `<= 1e-4`. The default-cadence
value of the statistic is computed from the same run by decimation (every 10th output) as
`u3`.

**FROZEN quadrature.** Trapezoidal in `t` on the output samples; at a cycle boundary the
value of `D` is obtained by linear interpolation between the two samples bracketing the
crossing. The trapezoid is second-order accurate; its convergence is measured on the
analytic control C4 (halving `dt` reduces the error by `>= 4`), and its size on the real
series is `u3`.

### 5.5 The phase scatter, the independent phases, and the quantified uncertainty

**FROZEN reports, per footing and never pooled:**

- **phase scatter** of `D` over all outputs in `W`: min, 5%, 25%, median, 75%, 95%, max,
  mean, and the count of outputs with `D >= 1` (with their `z`);
- **the cycle values** `D_bar_c`: min, median, max, and the histogram's extreme deciles;
- **the number of independent phases sampled**: (i) `n_c`, the number of complete cycles —
  the number of independent realizations of the oscillation; (ii) **phase coverage** —
  folding every sample time in `W` onto `[0,1)` by `((t_k - t*_first)/P_bar) mod 1` and
  counting the non-empty bins of 50 equal bins; (iii) the Kish effective sample size of the
  `D` values in `W`, `n_eff = (sum D)^2 / sum D^2`.

**FROZEN uncertainty components** (each printed in units of `D_bar`):

- `u1` = standard error of the cycle mean: `std(D_bar_c, ddof=1)/sqrt(n_c)` — the
  cycle-to-cycle scatter, i.e. the phase-averaging residual;
- `u2` = **the phase-independence test**: the same estimator on the window shifted by
  `P_bar/2` in time (both endpoints, median recomputed inside the shifted window);
  `u2 = |D_bar - D_bar_shift|`;
- `u3` = **the sampling/quadrature error**: `|D_bar - D_bar_decimated|`, the decimated
  series being the device's default `0.02` Gyr cadence from the same run;
- `u4` = **the resolution systematic**: `|D_bar(N) - D_bar(2400)|/D_bar(2400)` for
  `N in {600, 1200, 4800}`, per rung, with each rung's window coverage (fraction of `W`
  with `R_fold > 0`) printed. `u4` is the systematic the SURFACE lane named
  (resolution-limited caustic) and this lane quantifies it instead of naming it.
- The total envelope is reported as `D_bar` with `u1`, `u2`, `u3` and the largest `u4`
  printed beside it — never combined into a single invented error bar.

**FROZEN branch decomposition (diagnostic).** Outputs in `W` split by `R_fold >= M`
(outer branch) and `R_fold < M` (inner/pericentre branch): each branch's time fraction and
its own trapezoid mean of `D`. This measures the mixture structure SURFACE described (the
surface alternates between the core's outer caustic and the infalling shell) without
changing the statistic.

### 5.6 Frozen sensitivities (printed beside; never substituted)

1. the plain whole-window trapezoid mean of `D` over `W` (no cycle trimming, edges
   included);
2. the median of `D` over `W`;
3. the length-weighted cycle mean, `sum(D_bar_c * (t_b-t_a)) / sum(t_b-t_a)`;
4. the **apocentre-pinned** reading: for each cycle, the `D` at the output of maximum
   `R_fold` within the cycle, averaged over cycles (an upper-surface pin);
5. the **pericentre-pinned** reading: the `D` at the output of minimum `R_fold` within the
   cycle, averaged over cycles (the most favourable pin — a lower-surface pericentre
   passage);
6. the window variants `[0.50,0.25]`, `[0.60,0.15]`;
7. the decimated (`0.02` Gyr) value of 1;
8. the resolution ladder values of 1.

## 6. The comparison rule and the G0b survival rule

**FROZEN target.** `D_bar >= 1` on each footing separately (canonical
`a0 = 9.3603e-11 m s^-2`, alt `1.1312e-10 m s^-2`); PASS iff both. Footings are never
pooled.

**FROZEN charitable reading (printed beside; not the target).**
`D_bar >= 1 - X/<C_law/M_b>` with `X = 5.41` and `<C_law/M_b>` the same cycle-weighted
mean of `C_law/M_b`. A required value below zero is passed by any positive delivery and is
printed as the frozen formula, not as evidence.

**FROZEN G0b survival rule.** The G0b conclusion under test is QW5_G0B_POST's
"target FAIL / UNCHANGED". This lane tests the part a statistic change can move:

- the **target-FAIL part SURVIVES** iff `D_bar < 1` on both footings **and** every
  average-type estimator of section 5.6 (whole-window mean, length-weighted mean, both
  window variants, the decimated value, both pins, and all three ladder rungs) is `< 1` on
  both footings. If any average-type estimator is `>= 1`, the report says **DOES NOT
  SURVIVE** and names that estimator with its number.
- The single-phase maximum is **not** an average-type estimator: outputs with `D >= 1` are
  counted and printed with their `z` (the phase at which a single output crosses 1), and
  the report states plainly that the delivery touches 1 at that phase and nowhere else if
  that is what is measured.
- the **UNCHANGED part is POST's and is not re-read**: it is a statement about `D_3` at
  the record's `R_3` under four continuation arms, a surface this lane does not touch. The
  lane reports the one thing the statistic change says about it: at a breathing caustic a
  single-phase comparison has no discriminating power (an arm movement of a few percent is
  far below the phase scatter), which is a finding about the instrument, not a regrade.

## 7. Checks and thresholds (fixed here)

Every check prints `[name] measured: <value>` / `threshold: <rule>` / `PASS|FAIL`.

- **G1 — the harness is the device.** `ARM = B` (null), `log10 M_b = 10.45`, canonical,
  `N = 2400`, the device's default `0.02` Gyr cadence, must reproduce the committed stored
  S-cos run `csd1_canonical_M10.45_N2400_A11.3.json` **bit-identically** over all 72
  columns and every shared output time (max relative deviation `<= 1e-9`, NaN positions
  identical). FAIL => `OPEN`.
- **G2 — the arm is QW5_G0B_POST's.** `MS` at `10.45` and `11.5`, both footings,
  `N = 2400`: `D_ext(z = 0)` equals POST's committed values (`0.005464641` / `0.008326078`
  canonical, `0.004953954` / `0.007535460` alt) to `<= 1e-6` relative. FAIL => `OPEN`.
- **G3 — the statistic exists.** At `N = 2400`, both footings: every output in `W` has
  `R_fold > 0` and `Q > 0`; `n_c >= 5` complete cycles; `P_bar` finite. FAIL => `OPEN`
  (the exact failing condition printed: no surface at an output, too few cycles, or a
  degenerate median).
- **G4 — conservation.** Label charge `|sum dM - q_tot|/q_tot <= 1e-12`; the exact count
  ledger at the moving surface (the SURFACE convention, side `r <= R_fold`) residual
  `<= 1e-12` over the window segment; `max Q/q_tot <= 1`. FAIL => `OPEN`.
- **G5 — the benchmark runs complete.** Both `10.75` runs reach `z <= 0.05` with no stop
  condition, and the output nearest `z = 0.3` exists. FAIL => `OPEN`.
- **G6 — the estimator is right on a known answer.** C3's analytic oscillator: a
  sinusoid `D = d0 + d1 sin(2 pi t/P)` and a two-state switch `D = D1/D2` on a known
  period, both sampled at the lane cadence, recover their exact cycle mean to `<= 1e-6`
  relative and the cycle count is exact. FAIL => `OPEN`.
- **G7 — the record's own number is readable.** C5 recomputes the frozen benchmark
  `0.08570` / `0.07770` from the stored CSD1 JSONs to `<= 1e-4`. FAIL => `OPEN`.
- The resolution ladder is **not** a gate: each rung reports coverage, `D_bar` and `u4`;
  a rung with incomplete coverage is reported with the fraction and flagged, never
  repaired and never allowed to suppress the `N = 2400` result.

## 8. Twins and controls

Twins must **FAIL on content** (exit 1 with the catching numbers printed); controls must
**pass** (exit 0). A twin that passes means the criteria were wrong and the report must say
so in `DEPARTURES.md`.

Twins:

- **T1 — phase maximum masquerading as the average.** Present `max_t D` as the
  phase-independent statistic. Catch required: `max_t D / D_bar >= 5` on both footings and
  `max_t D >= 1` while `D_bar < 1` (the SURFACE phase range makes this a content catch: a
  maximum is not an average).
- **T2 — ratio of averages masquerading as the average of ratios.** Present
  `<Q>/<C_law>` (the delivery of the mean) as `<Q/C_law>` (the mean of the
  delivery). Catch required: `|ratio-of-averages - D_bar| / D_bar >= 0.20` on both
  footings (Jensen gap between the two functionals).
- **T3 — a pinned phase masquerading as a phase-independent statistic.** Present the
  pericentre-pinned reading of 5.6 as the statistic. Catch required:
  `D_peri / D_bar >= 2` on both footings — a pin chooses its answer.
- **T4 — one cycle masquerading as the phase average.** Present a single complete cycle's
  mean as the statistic. Catch required: the estimator gate rejects it structurally
  (`n_c = 1 < 5`) and the report's word is `OPEN`, plus the numeric difference from
  `D_bar` printed. The twin exits 1 because the gate it must pass is `n_c >= 5`.

Controls:

- **C1 — null-arm reproduction** (G1), 72 columns x every shared output, bit-identical.
- **C1b — dense-cadence equivalence**: the dense `MS` run at `10.75` reproduces SURFACE's
  committed single-phase `D_3` at `z = 0.3` to `<= 1e-4`.
- **C2 — MS-arm reproduction** (G2), four cells.
- **C3 — analytic phase-average estimator** (G6): sinusoid and two-state switch, exact
  means recovered, cycle count exact.
- **C4 — quadrature order**: on the sinusoid, the trapezoid error at `dt` and at `dt/10`
  must fall by `>= 50` (second order: `10^2 = 100`, allowing interpolation effects).
- **C5 — reader control** (G7): `0.08570` / `0.07770` from the stored CSD1 JSONs.

## 9. Verdict words (frozen)

- **`PHASE-INDEPENDENT D_3 (numbers; PASS|FAIL)`** iff G1-G7 pass. The word after the
  semicolon is the target word: **PASS** iff `D_bar >= 1` on both footings, **FAIL**
  otherwise. The REPORT prints `D_bar` per footing, `u1`-`u4`, the phase scatter, the
  independent-phase counts, the branch decomposition, and the G0b survival sentence.
- **`OPEN (exact step)`** iff any of G1-G7 fails; the exact failing condition and the step
  are printed.
- The lane never writes a gate word, never adopts the arm, never regrades G0b, and never
  claims closure beyond the scope measured.

## 10. Hypothesis set attached to every number

The 2400-shell device `fable52_push/FLD1_fold_reach/fld1_shells.py` at `0d9227c7d5` with
CSD1's insertions at `c7b3195af1`; `A = 11.3`, `z_i = 10`, scaled grid `X in [0.03, 15]
XM`, `EPS = 1 kpc`, `FW = 1.2` (inactive in `MS`), KDK leapfrog with the device's own
`dt` rules, output cadence `0.002` Gyr in this lane (default `0.02` Gyr for C1 and
`u3`); arm `MS` (S1/S2); stop thresholds `r_min < 1e-3` kpc, wall cap 2700 s, step cap
4e6; footings through KD1's settings (`kd1.json`, `c4008a456c`), `a0` per footing;
`mu_K` dust off; no random draws; no network; no CMB input anywhere in the chain. The
accounting: `C_law = mph` (CSD1's own), `Q` includes the shells at `R_fold`, `R_ta` is
FLD1's own `v <= 0` column. Nothing in this lane is a statement about 5.41, which stays
FITTED.

## 11. Deliverables and commit discipline

`FROZEN_CRITERIA.md` (this file, alone first); `REPORT.md`; `DEPARTURES.md`;
`SOURCES.md`; the engine, analysis, twin and control scripts with their `.out` captures
and `QW5_G0B_PHASE_results.json`; `twins/` and `twins/controls/`; `_scratch/` holds the
run JSONs and is untracked. Pathspec commits only; `git diff --cached --name-status`
before every commit; unstage anything foreign; `index.lock` polled in a bounded loop and
never deleted; no absolute repo paths in committed outputs; every committed file ends with
the termination line. Footings never pooled. No network. No fabricated numbers: a measured
FAIL is the deliverable.

## 12. Doors closed (carried; not reopened)

- QW4_G0B_FLUX: the identity is verified with the corrected sign and the target is not
  reached; `D_3 = 0.08570` / `0.07770` at the record's `R_3` is the frozen benchmark.
- QW5_G0B_POST: the device reproduces bit-for-bit; the continuation moves `D_3` by
  `<= 1.168 %` at `R_3`; the target FAILs 11.5-12.8x short; the band identity holds
  0.935-1.002 where the arms complete.
- QW5_G0B_SURFACE: the derived surface exists, is a single oscillating caustic shell, and
  `D` at it is phase- and resolution-limited; the surface change buys no robust gain. This
  lane supplies the statistic named there and re-reads none of its numbers.
- QW5_FORMATION_CONT: fold caustic at the inner material edge; multi-stream continuation
  EXISTS modulo the energy gate; `tau*` is convention-dependent.
- `CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`: 5.41 free; changing rules 5 or 6 is a
  new candidate and out of scope.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
