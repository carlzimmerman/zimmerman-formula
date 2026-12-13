# QW5_G0B_PHASE — the phase-independent delivery statistic: the target FAIL survives, and the phase lottery is now measured

**Word: `PHASE-INDEPENDENT D_3 (numbers; FAIL)`.** The statistic is frozen and measured: the
mean over complete oscillation cycles of the per-cycle time average of
`D = Q(R_fold)/C_law(R_fold)` at the inherited fold surface, window `z in [0.20, 0.55]`,
`0.002` Gyr sampling, trapezoid quadrature, cycles delimited by ascending crossings of the
window's median `R_fold`. **`D_bar = 0.025495` canonical / `0.023443` alt against 1** — FAIL by
**39.2x / 42.7x**. **G0b's target-FAIL part SURVIVES** the statistic change: `D_bar < 1` on
both footings and **every** average-type estimator I froze beside it is `< 1`, including the
most favourable phase-selected reading available (the pericentre pin, `0.443054` / `0.444610`,
still **2.26x / 2.25x short**). What the statistic change actually moves is the *reading of the
single phases*: the frozen benchmark at `z = 0.3` is **3.4x / 3.3x above** the phase average on
both footings, the phase maximum is **42x** above it (canonical), and the two footings land on
opposite sides of it (`0.09353 = 3.67x D_bar` canonical, `0.00419 = 0.179x D_bar` alt). The
one-phase numbers were a lottery; the average is not.

Criteria `FROZEN_CRITERIA.md` committed ALONE first at `4fd218f7f0`, before any script, run
or number of this lane existed. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (`a0 = 9.3603e-11 m s^-2`) and alt
(`1.1312e-10`) are never pooled. Every number below is produced by `qw5_ph_engine.py`
(13 runs), `qw5_ph_analyze.py`, `qw5_ph_twins.py` or the control scripts, or read from a
committed file named inline; the merged record is `QW5_G0B_PHASE_results.json`, the run
table `qw5_ph_driver.out` and the analysis `qw5_ph_analyze.out`.

## 1. The defect, and what was frozen

QW5_G0B_SURFACE derived the accounting surface from the continuation and then reported its
own limitation (REPORT section 4, open step 2): the surface is a **single oscillating caustic
shell**; over `z = 0.20-0.55` `D` at it runs `0.00446-1.03431` canonical and
`0.00402-0.90857` alt, so the frozen `z = 0.3` benchmark samples **one orbital phase per
footing**. A statistic that reports a different answer depending on where the benchmark's
redshift falls inside a breath is not an instrument.

`FROZEN_CRITERIA.md` fixed, before any number existed: the statistic (section 5.1), the
window (5.2), the cycle definition (5.3), the sampling and quadrature (5.4), the phase
scatter and independent-phase counts (5.5), the four uncertainty components, the branch
decomposition, the comparison and G0b-survival rules (section 6), the gates G1-G7
(section 7), and the twins and controls (section 8). The surface definition, the device and
the `MS` arm are inherited **verbatim** from QW5_G0B_SURFACE and are not changed.

**Option (a), the phase average, was chosen over option (b), a phase-pinned surface**, for
three reasons fixed in the criteria before the numbers: a pin is a choice among physically
equivalent phases and the measured phase range is a factor ~230, so a pin can be made to read
anything in that range by choosing it; an average over complete cycles has no pin, and its
residual dependence on where the window sits is *measurable* (it is `u2` below) rather than
chosen; and the average is the reading most generous to the claim under test — if the
phase-averaged delivery reached 1 the target would be met on average. The pins were not
discarded: both are computed and printed (5.6), and they are inside the survival rule.

## 2. The controls: this is the device, and this is the estimator

| check | measured | rule | word |
|---|---|---|---|
| G1 null arm vs the committed S-cos device, 667 rows x 72 columns | **0.000e+00**, bit-identical, every stored output time matched | `<= 1e-9` | **PASS** |
| G2 `MS` arm vs QW5_G0B_POST's committed `D_ext(z=0)`, four cells | `0.005464641 / 0.008326078 / 0.004953954 / 0.007535460`, rel **0.00e+00** | `<= 1e-6` | **PASS** |
| C1b dense cadence (0.002 Gyr) vs SURFACE's committed single-phase `D_3` | `0.093531647 / 0.004192729`, rel **0.00e+00** | `<= 1e-4` | **PASS** |
| C3 the estimator on three known answers (sinusoid, two-state switch, asymmetric piecewise-linear) | rel `1.1e-16 / 1.5e-07 / 2.2e-16`; cycle count 13 = exact | `<= 1e-6`, count exact | **PASS** |
| C4 quadrature order on a smooth non-periodic integrand | error `9.72e-08` at 0.002 Gyr, `9.72e-06` at 0.02 Gyr, ratio **100.0** | ratio `>= 50` | **PASS** |
| C5 the frozen benchmark read from the stored CSD1 JSONs | `0.08570` / `0.07770`, rel `3.5e-05 / 1.6e-05` | `<= 1e-4` | **PASS** |

The null arm reproduces the committed device column for column; the `MS` arm reproduces
QW5_G0B_POST's committed numbers exactly on all four cells; and the dense cadence that this
lane's sampling needs is **the same trajectory to machine precision** — the device's `dt`
rule does not read `out_dt_gyr`, so the step sequence is unchanged. C1b's reference is
SURFACE's committed results JSON at full precision (`0.0935316469025393` /
`0.004192728874592202`); the REPORT's rounded `0.09353 / 0.00419` differs from it by its own
3-digit rounding (DEPARTURES D2).

## 3. The number, per footing

Frozen window `z in [0.20, 0.55]`; the runs reach `z <= 0.05` with no stop; every output in
the window has a defined surface (`coverage = 1.0` on both footings, 1521 / 1522 outputs).

| | canonical | alt |
|---|---|---|
| **`D_bar` (the statistic)** | **0.025495** | **0.023443** |
| complete cycles `n_c` | 29 | 26 |
| mean cycle length `P_bar` (Gyr) | 0.1002 | 0.1024 |
| window median `R_fold` (kpc) | 13.94 | 15.15 |
| `u1` cycle SE | 1.13e-03 (4.4 %) | 1.08e-03 (4.6 %) |
| `u2` half-period window shift | **4.03e-08 (1.6e-04 %)** | **1.04e-06 (4.4e-03 %)** |
| `u3` decimation to the device's 0.02 Gyr | 1.66e-03 (6.5 %) | 2.20e-03 (9.4 %) |
| `u4` resolution ladder, largest | 3.31e-03 (13.0 %) | 3.56e-03 (15.2 %) |
| worst window variant (`z` 0.50-0.25 / 0.60-0.15) | 5.3 % | 4.7 % |
| phase bins filled (of 50) | **50** | **50** |
| Kish effective sample size | 164.8 of 1521 | 161.7 of 1522 |

**Phase scatter of `D` over the window** (min / 5 % / 25 % / median / 75 % / 95 % / max):

- canonical `0.00446 / 0.00497 / 0.00606 / 0.00849 / 0.01596 / 0.08345 / 1.06858`;
- alt `0.00398 / 0.00444 / 0.00551 / 0.00820 / 0.01571 / 0.06679 / 0.90857`.

**Outputs with `D >= 1`:** canonical **2 of 1521**, at `z = 0.3916` and `z = 0.3572`, both at
`R_fold ~ 0.877 kpc` (the pericentre); alt **0 of 1522**. The phase at which a single output
crosses 1 exists on one footing, at two outputs out of fifteen hundred, and the average over
phases does not come near it.

**Per-cycle values** `D_bar_c`: canonical min `0.01879`, median `0.02386`, max `0.03988`
(cycle lengths 0.080-0.127 Gyr); alt min `0.01651`, median `0.02132`, max `0.03568`. The
per-cycle spread is a factor 2.1, the phase scatter a factor 240: the average is stable
because every cycle is averaged whole.

**The two branches** (frozen diagnostic, split at the window median): outer branch (`R_fold
>= 13.94 kpc`) 50.0 % of outputs, trapezoid mean **0.006222**; inner/pericentre branch 50.0 %,
trapezoid mean **0.037404** (canonical; alt `0.007364 / 0.031001`). The surface alternates
between the core's outer caustic and the infalling shell at pericentre; the delivery is ~6x
larger on the tight branch, and the phase average is the mixture.

**The charitable reading** is negative on both footings (`1 - 5.41/<C_law/M_b>` with the
cycle-averaged `<C_law/M_b>` = 1.0508 canonical / 1.2086 alt), so it is passed by any
positive delivery. It is printed as the frozen formula and is **not** evidence; the frozen
target is 1.

## 4. What the statistic does to the single-phase readings

| reading | canonical | alt |
|---|---|---|
| the statistic `D_bar` | 0.025495 | 0.023443 |
| SURFACE's single phase at `z = 0.3` | 0.093532 = **3.67x** `D_bar` | 0.004193 = **0.179x** `D_bar` |
| the frozen record benchmark `D_3` (QW4) | 0.08570 = **3.36x** `D_bar` | 0.07770 = **3.31x** `D_bar` |
| the apocentre pin (widest surface) | 0.004908 (R 21.70 kpc) | 0.004348 (R 22.03 kpc) |
| the pericentre pin (tightest surface) | 0.443054 (R 1.49 kpc) = **17.4x** `D_bar` | 0.444610 (R 1.34 kpc) = **19.0x** `D_bar` |
| the whole-window mean (no cycle trimming) | 0.024822 | 0.022281 |
| the median over phases | 0.008489 | 0.00820 |
| the length-weighted cycle mean | 0.025190 | 0.023072 |
| window `z` 0.50-0.25 | 0.026859 (21 cycles) | 0.024538 (21) |
| window `z` 0.60-0.15 | 0.025636 (38 cycles) | 0.023487 (33) |
| the device's own 0.02 Gyr cadence (`u3`) | 0.023834 | 0.025648 |

Read plainly. (i) The **frozen benchmark sits 3.3-3.4x above the phase average on both
footings** — the record's one-phase reading overstates the average delivery by the same factor
on each footing, so the coincidence between the two footings' frozen values is a property of
the benchmark, not of the delivery. (ii) The two
footings' single-phase values straddle the average in opposite directions (3.67x above
canonical, 0.179x below alt): the coincidence of the canonical value with the frozen number
was a phase, not a delivery. (iii) The **pins span a factor 90** (`0.0043` to `0.4446`), which
is why the criteria refused option (b): a pin can be made to read almost anything between the
mean and 17-19x the mean. (iv) The average is robust to the window (`<= 5.3 %`) and to the
half-period shift (`1.6e-04 %`), and it is **not** robust to the sampling cadence (`6.5-9.4 %`
if the device's own 0.02 Gyr cadence is used, because the 0.1 Gyr oscillation then gets only
5 samples per cycle) — the dense cadence is a requirement of the instrument, not a luxury.

## 5. The resolution systematic (`u4`), quantified instead of named

SURFACE named the resolution limitation; this lane measures it on the statistic.

| `N` | canonical `D_bar` | `n_c` / `P_bar` | alt `D_bar` | `n_c` / `P_bar` |
|---|---|---|---|---|
| 600 | 0.025925 | 6 / 0.4008 | 0.024525 | 6 / 0.4000 |
| 1200 | 0.025603 | 14 / 0.1970 | 0.022013 | 14 / 0.1968 |
| **2400** (primary) | **0.025495** | 29 / 0.1002 | **0.023443** | 26 / 0.1024 |
| 4800 | 0.028808 | 60 / 0.0499 | 0.027000 | 60 / 0.0498 |

Every rung has `coverage = 1.0` and completes with no stop (`steps` canonical 141750 /
244915 / 421652 / 718016; alt 146346 / 254105 / 439404 / 752359; wall 19-1029 s). The ladder **spans 13.0 % canonical /
15.2 % alt**, with **no monotone trend** (0.02593, 0.02560, 0.02550, 0.02881 canonical): the
surface's median radius falls by 4x across the ladder (35.6 -> 8.7 kpc) and the level-crossing
period with it (0.40 -> 0.05 Gyr) — the surface switches between its two branches more often
as the label map resolves more folds — while `D_bar` stays within a few percent until the
finest rung. **The statistic is far more stable than the surface it is measured on, and it is
not converged**: the continuum limit is not established, and that is the honest size of this
number.

## 6. Does G0b's conclusion survive?

**The target-FAIL part SURVIVES — it is strengthened, not weakened.** Under the frozen rule
(section 6) the FAIL survives iff `D_bar < 1` on both footings and every average-type
estimator is `< 1`. The measured list is in the table above; **the largest of them all is the
pericentre pin at 0.443054 / 0.444610, still 2.26x / 2.25x below 1**. No estimator I froze
reaches 1 on either footing. The single-phase maximum does reach 1 on canonical (1.06858, at
two outputs of 1521); it is not an average, it is counted and printed, and it is the exact
reading the statistic exists to stop being quoted.

**The `UNCHANGED` part is QW5_G0B_POST's and is not re-read here.** That number — the
continuation arms moving `D_3` by `<= 1.168 %` — is a statement about the record's `R_3`, a
stable surface this lane does not touch. What the statistic change says about it is a finding
about the *instrument*, and it is stated plainly: at a breathing caustic a single-phase
comparison has **no discriminating power** — the phase scatter spans a factor 240 and the
per-cycle spread a factor 2.1, so a few-percent arm movement is two to three orders of
magnitude below the phase noise. `UNCHANGED` is meaningful at `R_3` and is not extendable to
the caustic on this evidence. That is not a regrade of POST; it is the reason the caustic
needed a different statistic.

**Quantified uncertainty of the statement.** `D_bar = 0.025495` canonical with `u1` 4.4 %
(cycle-to-cycle), `u2` 1.6e-04 % (phase), `u3` 6.5 % (sampling), `u4` 13.0 % (resolution,
non-monotone), window variants `<= 5.3 %`; `D_bar = 0.023443` alt with 4.6 % / 4.4e-03 % /
9.4 % / 15.2 % / 4.7 %. **Every one of these components is at most 15 %, and the distance to
the target is 39x / 43x** — the FAIL cannot be moved by any of them, nor by any pin, nor by
any window, nor by any rung of the ladder. The honest residual is the opposite: the number is
resolution-limited at the 15 % level, so the *value* is not a converged delivery; the *FAIL* is.

## 7. Twins and controls

| | script | result |
|---|---|---|
| T1 | `twins/T1_phase_max_masquerade.py` | **FAILS AS REQUIRED**: `max_t D / D_bar` = 41.91 / 38.76 (a maximum is not an average) |
| T2 | `twins/T2_ratio_of_averages.py` | **FAILS AS REQUIRED**: `<Q>/<C_law>` = 0.008922 / 0.007846 vs `D_bar`, rel 0.650 / 0.665 |
| T3 | `twins/T3_pinned_phase.py` | **FAILS AS REQUIRED**: pericentre pin / `D_bar` = 17.38 / 18.97 |
| T4 | `twins/T4_one_cycle.py` | **FAILS AS REQUIRED**: one cycle vs the `n_c >= 5` gate (rel 0.138 / 0.161 beside it) |
| C1 | `twins/controls/C1_null_reproduction.py` | **PASS**: 667 rows x 72 columns, bit-identical |
| C1b | `twins/controls/C1b_dense_equivalence.py` | **PASS**: rel 0.00e+00 against SURFACE's committed `D_3` |
| C2 | `twins/controls/C2_ms_reproduction.py` | **PASS**: four cells, rel 0.00e+00 |
| C3 | `twins/controls/C3_analytic_estimator.py` | **PASS**: three shapes, `<= 1.5e-07`, cycle count exact |
| C4 | `twins/controls/C4_quadrature_order.py` | **PASS**: error ratio 100.0 |
| C5 | `twins/controls/C5_benchmark_reader.py` | **PASS**: 0.08570 / 0.07770 |

Twins failing as required **4/4**; controls passing **6/6** (`qw5_ph_twins.out`).

## 8. What this establishes, and what it does not

It establishes, with numbers and per footing: the statistic is defined, frozen and computable
at the inherited surface; the device, the arm and the dense cadence are the record's (bit-
identical / exact / machine precision); the estimate is exact on three known answers and its
quadrature is second order (ratio 100.0); **`D_bar = 0.025495` canonical / `0.023443` alt
against 1, FAIL by 39.2x / 42.7x**; the phase scatter is a factor 240 (canonical) with a
per-cycle spread of 2.1; 29 / 26 complete cycles are sampled with 50/50 phase bins filled and
Kish `n_eff` 165 / 162; the statistic is phase-neutral to `1.6e-04 %` under a half-period
window shift and stable to `<= 5.3 %` across windows, `6.5-9.4 %` across sampling cadences
and `13-15 %` across the resolution ladder; the single-phase `z = 0.3` values sit 3.67x above
(canonical) and 0.179x below (alt) the average, and the frozen benchmark 3.4x / 3.3x above it;
and **G0b's target FAIL survives every frozen estimator, the most favourable included**.

It does not: produce a converged continuum delivery at the caustic (the ladder spans 13-15 %
with no monotone trend); establish the delivery at the record's `R_3` under the new statistic
(a different surface, not measured here); re-read QW4's, POST's or SURFACE's numbers; reopen
G0b; or change any gate word. 5.41 stays FITTED and nothing here is evidence about it.

## 9. Remaining open steps (named)

1. **The continuum phase-space core** (SURFACE open step 1, still the binding one): a
   representation that resolves the enclosed mass at the caustic. The statistic is stable to
   13-15 % across `N = 600..4800` but is not convergent; shell merging or a phase-space
   interpolant is what would make `D_bar` a converged number.
2. **The wall-off regularization of `U(y) -> a0`** (POST D7): the inner shell oscillates
   through the singular passage; that oscillation is what makes the surface breathe.
3. **A phase-independent statistic at the record's `R_3`** for the four continuation arms:
   the `<= 1.168 %` comparison is single-phase. Re-running the arms through this estimator is
   the way to make the arm comparison discriminating — this lane does not do it.
4. **A caustic-adapted transport identity** (SURFACE open step 5): the count ledger holds to
   1e-14; the smooth-band estimator does not apply at a fold.
5. **A device-calibrated pressure arm** (POST open step 3) and the fold-tracking continuum
   `tau*` (FORMATION_CONT): unchanged, still open.
6. **5.41 stays FITTED**; nothing here is evidence about it.

## 10. Hypothesis set attached to every number

The 2400-shell device `fable52_push/FLD1_fold_reach/fld1_shells.py` at `0d9227c7d5` with
CSD1's insertions at `c7b3195af1`; `A = 11.3`, `z_i = 10`, scaled grid `X in [0.03, 15] XM`,
`EPS = 1 kpc`, `FW = 1.2` (inactive in `MS`), KDK leapfrog with the device's own `dt` rules,
output cadence `0.002` Gyr (`0.02` for G1 and for `u3`), arm `MS` (S1 exact rank charge in
force and wall radius; S2 reflection off, `r < 0` mirrored with `v -> -v`), stop thresholds
`r_min < 1e-3` kpc / wall cap 2700 s / step cap 4e6; footings through KD1's settings
(`kd1.json`, `c4008a456c`), `a0` per footing; `mu_K` dust off; no random draws; no network;
no CMB input anywhere in the chain. The accounting: `C_law = mph` (CSD1's own), `Q` includes
the shells at `R_fold`, `R_ta` is FLD1's own `v <= 0` column, the window median `R_fold` sets
the cycle level. The surface is the outermost label-map fold of the turned-around material,
inherited unchanged from QW5_G0B_SURFACE FROZEN_CRITERIA section 2.

## 11. Reproduction

```
cd qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE
python3 -B qw5_ph_driver.py     # 13 runs (2 primary + 6 ladder + 4 record + 1 null), 5 workers, ~1290 s
python3 -B qw5_ph_analyze.py    # G1-G7, the statistic, u1-u4, the record context, verdict -> results JSON
python3 -B qw5_ph_twins.py      # twins 4/4 fail, controls 6/6 pass -> qw5_ph_twins.out
```

Read-only inputs: `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/*.json`,
`fable52_push/FLD1_fold_reach/fld1_shells.py`, `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py`,
`closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json`, QW5_G0B_SURFACE's and QW5_G0B_POST's
committed results — pinned in `SOURCES.md`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
