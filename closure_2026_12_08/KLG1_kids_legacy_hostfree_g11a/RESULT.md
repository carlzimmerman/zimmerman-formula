# KLG1 RESULT: G11a around host-free lenses on the KiDS-Legacy shear

Written 2026-12-08 23:20 UTC. Criteria: KLG1_CRITERIA.md (frozen, committed alone first). Code committed before any run and not
edited. Departures D1 to D3 in DEPARTURES.md (written before any Legacy number). Arrival check: ARRIVAL.md
(committed alone before any shear value was read). Opened on Carl's words "yes GO"; run on Opus subagents on his
words "launch with opus subagents". One stack, one grade, no re-run.

## The word (frozen wording, per footing, never pooled)

| footing | word |
|---|---|
| canonical | **FAILS AROUND HOST-FREE LENSES ON THE NEW SHEAR**, FRAGILE |
| alt | **FAILS AROUND HOST-FREE LENSES ON THE NEW SHEAR**, FRAGILE |

FRAGILE on both footings because the additive form of the data (F1) reads PASSES, with and without the randoms
subtracted. The mark does not rest on the randoms row alone, so D1's limit is not its only basis.

G11a's frozen word for form B is unchanged (FAILS). This lane is information for Carl's decision only.

## What was measured

Form B's prediction against the record's own tangential-shear stack around the 40,667 HF230 lenses, with shear from
the one public KiDS-Legacy file (40,894,394 sources), graded exactly as HFG1 graded KiDS-1000.
A = data / model per radius group; a group passes if |A - 1| <= 2 sigma; chi^2 over 48 points passes if p >= 0.01.
12 of the 40,667 lenses have no source pair (line: 813), so coverage passes.

Each cell: A / sigma / (A - 1) in sigma. * marks a group outside 2 sigma.

| CENTRAL | 0.08-0.13 Mpc | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 | 1.3-2.7 | chi^2 / 48 | p |
|---|---|---|---|---|---|---|---|
| canonical, Legacy | 1.195 / 0.091 / +2.14 * | 1.004 / 0.083 / +0.05 | 0.997 / 0.083 / -0.03 | 1.217 / 0.090 / +2.41 * | 0.988 / 0.111 / -0.11 | 63.31 | 0.068 |
| canonical, KiDS-1000 (K0 = HFG1) | 1.286 / 0.111 / +2.58 * | 0.997 / 0.094 / -0.03 | 0.989 / 0.092 / -0.12 | 1.081 / 0.100 / +0.81 | 1.071 / 0.133 / +0.54 | 83.00 | 0.0013 |
| alt, Legacy | 1.084 / 0.082 / +1.02 | 0.958 / 0.079 / -0.54 | 0.976 / 0.081 / -0.30 | 1.209 / 0.090 / +2.32 * | 0.986 / 0.111 / -0.13 | 59.77 | 0.119 |
| alt, KiDS-1000 (K0 = HFG1) | 1.168 / 0.101 / +1.67 | 0.949 / 0.090 / -0.57 | 0.969 / 0.090 / -0.34 | 1.073 / 0.099 / +0.73 | 1.069 / 0.133 / +0.52 | 79.74 | 0.0027 |

Outer groups in dex (0.5-1.1 / 1.3-2.7 Mpc): Legacy +0.085 / -0.005 canonical, +0.082 / -0.006 alt;
KiDS-1000 +0.034 / +0.030 and +0.031 / +0.029.

FAVOURABLE (top concentration, two-halo term, c_F 0.005): every group passes but chi^2 fails,
81.79 (p 0.0017) canonical and 82.52 (p 0.0014) alt. So the word is FAILS, not NOT DECIDED.

## Fragility rows

| row | canonical | alt |
|---|---|---|
| variant m | FAILS (0.5-1.1 Mpc at +2.33 sigma; chi^2 63.60) | FAILS (+2.27; chi^2 61.29) |
| variant p | FAILS (0.08-0.13 at +2.19, 0.5-1.1 at +2.49; chi^2 64.11) | FAILS (+2.39; chi^2 59.48) |
| F1 additive, own covariance | PASSES (0.5-1.1 at +1.82; chi^2 49.87, p 0.40) | PASSES (+1.74; chi^2 47.18, p 0.51) |
| F1 additive, randoms subtracted (D1) | PASSES (0.5-1.1 at +1.96; chi^2 65.87, p 0.044) | PASSES (+1.88; chi^2 63.99, p 0.061) |
| F2 per-group jackknife | FAILS (0.5-1.1 at +2.66) | FAILS (+2.57) |

On KiDS-1000 the same rows read: canonical FAILS on every row; alt PASSES on F1 with own covariance only.

## What changed from KiDS-1000 to Legacy

- The overall misfit that failed KiDS-1000 is gone: chi^2 83.0 -> 63.3 (canonical), 79.7 -> 59.8 (alt); both now
  pass the chi^2 line.
- The innermost group's excess shrank: +2.58 -> +2.14 sigma canonical (still outside the line), +1.67 -> +1.02 alt.
- The 0.5-1.1 Mpc group moved up: +0.034 -> +0.085 dex canonical, +0.031 -> +0.082 alt, from inside 1 sigma to
  2.4 / 2.3 sigma above the model. This group now sets the word on both footings.
- The 1.3-2.7 Mpc group moved from +0.030 to -0.005 dex and stays inside 1 sigma.
- kappa_b recomputed on Legacy's W10 profile: 0.9756, 1.0077, 0.8407, 0.8039 (KiDS-1000: 1.1347, 1.1408, 0.8233,
  0.8558). With the KiDS-1000 values carried over (information) the row still FAILS: 0.5-1.1 Mpc at +2.83 / +2.76
  sigma, chi^2 72.1 / 66.6.

## Two readings, at equal strength

**Law reading.** On the newer shear the shape of form B's prediction fits 48 points with chi^2 63.3 / 59.8
(p 0.068 / 0.119), where KiDS-1000 gave p 0.0013 / 0.0027. On alt four of five groups sit within about 1 sigma. The
one group that sets the word is 2.3 to 2.4 sigma off against a 2 sigma line, and the additive form of the same data
passes on both footings.

**Data reading.** The frozen primary word is FAILS on both footings. The miss is in the 0.5-1.1 Mpc group with the
data above the model, the same group and sign as G11a's fail on B21's own sample (+0.142 / +0.139 dex), and it grew
when the shear was replaced. F2 raises it to 2.7 / 2.6 sigma. Stricter isolation does not remove it: the group reads
+0.070 to +0.076 dex in HF345 and HF460, and HF460 FAILS on both footings.

## Controls (all pass; a failed control would have made the word NOT EVALUABLE)

| control | result | line |
|---|---|---|
| K0 reproduction on KiDS-1000 (before the download) | sums identical, HFG1's chi^2 reproduced exactly | 1e-12 |
| Build checks (set sizes nested, KRR1 KA1-KA5, W10 chi^2 against ISO1) | all True, relative difference 0 | |
| Coverage | 12 zero-weight HF230 lenses | <= 813 |
| K1 calibration twin (400 planted truths) | grade passes in 0.7825, both footings | >= 0.70 |
| K1 bite twin (x 10^0.185 at 0.5-1.1 Mpc) | grade fails in 1.000 | >= 0.90 |
| K2 half-split null | -0.001 +- 0.063 | within 3 sigma |
| K3 cross-shear null | chi^2 38.3 / 48, p 0.839 | p >= 0.01 |
| Second route on sigma (patch bootstrap / jackknife) | 0.990 | [0.80, 1.25] |
| MUTATE (data x 10^-0.185 at 0.5-1.1 Mpc) | FAILS on both footings | must read FAILS |
| Lean | KLG1.lean exit 0; KLG1_MUTATE.lean exit 1 | 0 / 1 |

Notes on the controls.
- MUTATE reads FAILS as required, but the unmutated grade also reads FAILS, so its word alone does not
  discriminate here. The plant did take: the 0.5-1.1 Mpc group moved from +0.085 / +0.082 to -0.100 / -0.103 dex.
  The control that shows the grader bites is K1's bite twin. The frozen MUTATE's sign is opposite to the measured
  gap; it was run as frozen.
- The stage log carries KSY1's own two self-checks, printed FAIL. Neither gates this lane. Its K1 compares the
  first 2,000 lenses with KiDS-1000 sums and must differ on other shear. Its K2 second half prints the same FAIL
  (2.1e-02) on KiDS-1000 in K0.
- The Lean pair certifies the word arithmetic only (group tests, the chi^2 line, coverage, the word and FRAGILE
  logic), not the numbers, the data or the code. F2's and the variants' FAVOURABLE grades are not stored in the
  json, so their FAILS is certified on CENTRAL failing. It was written after the numbers.

## Information rows

- **HF345 (26,826 lenses):** canonical NOT DECIDED (0.08-0.13 Mpc at +2.23 sigma; chi^2 51.8), alt PASSES
  (chi^2 47.9). **HF460 (19,347):** FAILS on both (chi^2 94.7 / 89.8, p 6.7e-5 / 2.4e-4). On KiDS-1000 both subsets
  read PASSES (chi^2 45.6 / 44.2 and 49.3 / 47.8). Subsets are information, not a grade of form B.
- **LCDM on the same harness and the same Legacy profile (LFX1's chain, physics unchanged; information):** FAILS on
  every variant L0 to L6, both footings. L0 CENTRAL chi^2 7202.0 / 48 with the outer groups at -0.679 and -0.515
  dex; uncorrected chi^2 245.7. On KiDS-1000: 5559.8, -0.706 and -0.481. L2's 1.3-2.7 Mpc cell prints nan in the
  log because its amplitude is negative; that row FAILS either way.
- **Randoms around HF230, 0.5-1.1 Mpc:** mean +1.19 Msun/pc^2 against a median point sigma of 1.12 (D1 applies:
  the randoms follow KiDS-1000's footprint bookkeeping, and this touches the F1-with-randoms row only).
- **Wall times:** stack 294 s, grade 356 s, LCDM 242 s, MUTATE 181 s. 40,894,394 sources read; 181,431 of 181,477
  W10 lenses have source pairs.

## Limits

- **Partly independent only.** KiDS-Legacy re-measures the KiDS-1000 area and adds new area. Agreement with HFG1
  was the expected outcome; the two results are not two independent draws.
- **Post hoc sample.** HF230 was chosen after G11a had failed on B21's sample. G11a's gate sample is B21's.
- **Shape only.** The profile is normalised by kappa_b over 0.08-0.45 Mpc, so the absolute level is not tested.
- **Estimator as frozen:** no multiplicative shear correction, no boost factor, point photometric redshifts,
  no calibration by tomographic bin. The survey's file states its ellipticities carry no multiplicative correction.
- **A known additive systematic** in this estimator at 0.5-1.1 Mpc (KSY1), the group that sets the word. F1 is the
  row that treats the data additively, and it reads PASSES.
- **PRX1 section 6 does not cover this lane.** Nothing here changes a gate word or the gate's sample.
- **LCDM row:** one comparator chain on this harness, with this harness's corrections; not a statement about LCDM
  analyses that fit halo parameters to the same data.

## Not computed

- The significance of the shift between KiDS-1000 and Legacy in the 0.5-1.1 Mpc group (the catalogues share most
  of their area, so the errors are correlated).
- A stack on Legacy's new area alone (NEW-AREA: NOT RUN, as frozen).
- Any type split; LTP1's sealed late-type test was not run.
- Why the additive form and the primary form differ at the word's line.

## Data and credit

One file, KiDS_Legacy_NS_unblind_final.fits.gz, from the survey's public DR5 lensing page, fetched once,
anonymously, with no account and no terms accepted on Carl's behalf; not committed. Any write-up must carry the
survey's own acknowledgement text and cite its data-release papers.

## Files

klg1_stage_LEGACY.out/.json, klg1_grade_LEGACY.out/.json, klg1_lcdm_LEGACY.out/.json, klg1_MUTATE.out/.json,
KLG1.lean, KLG1_MUTATE.lean, KLG1_lean.out (empty: exit 0), KLG1_MUTATE_lean.out, ARRIVAL.md, DEPARTURES.md;
K0: klg1_*_K1000.*.

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED.
