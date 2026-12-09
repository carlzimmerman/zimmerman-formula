# RAW11 RESULT: G11a rebuilt from the raw KiDS shear

Written 2026-12-09. Criteria `FROZEN_CRITERIA.md` (committed alone first), ledger `ASSUMPTIONS_LEDGER.md`,
departures D1-D10 and review items R1-R7 in `DEPARTURES.md` (all written before any ESD, grade or word). The grade ran
once (`raw11_grade.out`); the information rows ran once (`raw11_info.out`). Opened on Carl's words "Yes, GO on
downloads". **No download was made**: every raw input was already on disk (DR4.1 gold shear, 21,262,011 sources;
KiDS-Legacy shear, 40,894,394 sources; the KiDS DR4 bright-sample lens photometry).

## Verdict (3 lines)

1. **Frozen word, both footings: NO VERDICT.** One control failed: K-plant-exact (0.107 / 0.109 against a 0.03 line);
   every other control passed. The would-be word is NOT DECIDED by section 4 as written. But every rescue cell
   switches off the measured neighbour term, which the ledger (C5) calls a bracket, not a rescue route. With that term
   on, no cell passes: 0 of 56 x 216 on either catalogue or footing.
2. **What the raw rebuild changes.** On our own stack, with our own level and errors, the 0.5-1.1 Mpc gap that
   carries G11a's frozen FAILS shrinks from +0.142 / +0.139 dex (6 sigma, B21's processed data) to +0.068 / +0.086
   on DR4.1 (1.8 / 2.3 sigma) and +0.035 / +0.053 on Legacy (1.1 / 1.7 sigma). No single swept assumption carries
   the change: each moves it by <= 0.046 dex.
3. **What still fails.** The binding miss is now 1.3-2.7 Mpc: data below the gate's model by 0.36-0.43 dex
   (7-8 sigma), chi^2 134-156 on 44. Only dropping the neighbour term, or replacing its counts with W10's own
   recount (information row D7), removes it. G11a's frozen word (FAILS) is unchanged; this lane changes no gate word.

## What was rebuilt (ledger: every inherited ingredient labelled RAW / OURS / EXTERNAL)

- **Data:** our own estimator on the raw ellipticities and weights. B21's processing (m, n(z) Sigma_crit, boost,
  randoms, covariance, amplitude) is replaced by our own choices, swept over 56 data cells per catalogue:
  - source cut dz in {0.1, 0.2, 0.3};
  - Sigma_crit at the point Z_B or averaged over a p(z);
  - additive term none or per-tile;
  - randoms on / off;
  - boost on / off;
  - lens photo-z bias in {-0.01, 0, +0.01} (1 + z).

  The level is fitted per bin on 0.08-0.45 Mpc against the model (GRADE-S). m cancels exactly there (K-m 1.7e-13).
  The covariance is our own 200-patch jackknife with the Hartlap factor.
- **Model:** the gate's own model (FBR1 A2 through ISO1's build: rule 6 at P9, counted-once fix). Its EXTERNAL
  inputs are swept over 432 cells per footing:
  - M* all-type shift {-0.10, 0, +0.095, +0.24} x early-type IMF {0, 0.15, 0.24};
  - cold gas x {0.5, 1, 2};
  - hot gas f_hot {0, 1} M*;
  - neighbour term a1 on / off;
  - c_F {0.005, 0.013, 0.024};

  plus FBR1's FAVOURABLE corner and the m / p layouts.
- **Symmetry row (Carl 11-13):** G11c (lensing = dynamics, R <= 0.31 Mpc, V3W's statistic) was recomputed on the
  same data cells. It **passes in every data cell** of both catalogues and footings. A = 1.36 / 1.24 at CENTRAL on
  DR4.1, against 1.129 / 1.035 on B21's data (our level sits above B21's; see kappa_b below). So no data choice that
  touches G11a breaks the passing row.

## The words

| footing | frozen word | would-be (section 4 as written) | with the measured neighbour term kept on |
|---|---|---|---|
| canonical | **NO VERDICT** (K-plant-exact) | NOT DECIDED (1,718 passing pairs on DR4.1, all a1 off) | FAILS (0 passing pairs, every data and model cell) |
| alt | **NO VERDICT** (K-plant-exact) | NOT DECIDED (1,068 passing pairs, all a1 off) | FAILS (0 passing pairs) |

Legacy gives the same picture: 2,058 / 1,734 passing pairs, all with a1 off. Lean: `RAW11.lean` exit 0,
`RAW11_MUTATE.lean` exit 1. They certify the word arithmetic only.

**A conflict between my own two frozen files, stated rather than resolved.** The ledger (C5) says a1 off "is a
bracket, not a rescue route". FROZEN_CRITERIA section 4 excludes only a2 from a credible rescue. The would-be
NOT DECIDED stands only on the literal section 4. Which reading counts is Carl's call; the control failure makes
the lane word NO VERDICT either way.

## CENTRAL cell (DR4.1, GRADE-S; log A data / model, sigma)

| footing | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 Mpc | 1.3-2.7 Mpc | chi^2 / 44 |
|---|---|---|---|---|---|---|
| canonical | -0.012 (-0.3) | +0.004 | +0.004 | **+0.068 (+1.8)** | **-0.425 (-7.4) \*** | 156.4 |
| alt | -0.035 | +0.006 | +0.022 | **+0.086 (+2.3) \*** | **-0.408 \*** | 152.0 |
| canonical, Legacy | +0.024 | -0.017 | -0.001 | +0.035 (+1.1) | -0.373 (-8.2) \* | 141.7 |
| alt, Legacy | +0.007 | -0.014 | +0.012 | +0.053 (+1.7) | -0.355 (-7.5) \* | 133.6 |
| gate, B21's data (FBR1 A2) | +0.036 | +0.028 | +0.052 | +0.142 (+6.2) | -0.316 (-8.6) | 319.0 / 48 |

The alt row's 0.08-0.13 Mpc and 0.15-0.25 Mpc cells come from the D3 information line. `raw11_grade.out` carries
every alt CENTRAL value.

- **Absolute grade (GRADE-A, our own calibration, information):** 0.5-1.1 Mpc reads +0.155 to +0.173 depending on m,
  close to the gate's +0.142. The inner groups also read +0.08 to +0.12 high.
- **So the raw shape gap is smaller.** In our data the inner profile sits relatively higher against the outer than
  in B21's. kappa_b = B21 / ours over 0.08-0.45 Mpc is 1.111, 0.895, 0.774, 0.832 (DR4.1) and 0.911, 0.827, 0.741,
  0.768 (Legacy).
- **The source is not identified.** Our swept ingredients do not produce it. B21's own n(z)-based Sigma_crit and
  their calibration per bin were not reproduced.

## Does each assumption move the 0.5-1.1 Mpc shape? (one at a time from CENTRAL, DR4.1 canonical / alt; Legacy beside it)

MOVES = |Delta| >= 0.02 dex. "Closes" = the group then passes.

| assumption | Delta log A at 0.5-1.1 Mpc | MOVES | G11c from raw |
|---|---|---|---|
| lens photo-z bias +-0.01 (1+z) | -0.006 / -0.005 (Legacy -0.010) | no | passes |
| source cut dz 0.1 / 0.3 | -0.001 / -0.010 | no | passes |
| Sigma_crit from p(z) | +0.000 | no | passes |
| per-tile additive term | -0.000 | no | passes |
| KSY1's query geometry (D2) | +0.001 | no | passes |
| m 0 / -0.04 | 0 exactly (shape) | no | passes (A shifts 2 %) |
| randoms off | +0.012 / +0.011 (Legacy +0.046) | Legacy only; chi^2 doubles (349 / 411) | passes |
| boost off | +0.027 | yes (up, worse) | passes |
| B21-correlation covariance | -0.007 | no | - |
| M* all-type -0.10 / 0 / +0.24 | +0.020 / +0.008 / -0.017 | -0.10 only (worse) | - |
| early-type IMF 0 / 0.24 | +0.007 / -0.012 | no | - |
| cold gas x0.5 / x2 | -0.003 / +0.003 | no | - |
| **hot gas f_hot = M*** | **-0.037 / -0.036** (Legacy -0.038) | **yes (closes)** | - |
| **neighbour term a1 off** | **+0.041** (G1M worse), **1.3-2.7 Mpc: -0.425 -> +0.058** | **yes** | - |
| c_F 0.005 / 0.024 | 0.000 | no | - |
| layout m / p | +0.012 / -0.009 | no | - |
| FAVOURABLE (LCDM-calibrated a2) | +0.035 (worse); 1.3-2.7 Mpc -0.111 | yes | - |

Every swept data-processing choice moves the 0.5-1.1 Mpc shape by <= 0.03 dex, except randoms off on Legacy
(+0.046). Of the model inputs, only the hot-gas mass and the neighbour term move it by more than 0.02. **The
1.3-2.7 Mpc miss is set by the neighbour term, not by any processing choice.**

## Information rows (`raw11_info.out`; sets no word)

| set (own model) | DR4.1 canonical / alt | Legacy canonical / alt |
|---|---|---|
| W10 with W10's own neighbour recount (D7) | FAIL: 0.5-1.1 +0.113 / +0.131 (2.9 / 3.3 sigma); 1.3-2.7 +0.083 / +0.104 pass; chi^2 58.8 / 63.4 | FAIL: +0.072 / +0.091 (2.2 / 2.7 sigma); chi^2 67.8 / 71.0 |
| f20 (93,020) | **PASS** (chi^2 41.9 / 42.2) | **PASS** (52.8 / 51.3) |
| f30 (57,265) | FAIL at 1.3-2.7 Mpc (-0.53 / -0.51) | FAIL at 1.3-2.7 Mpc |
| HF230 (40,667) | FAIL (0.5-1.1 -0.139 / -0.121; 1.3-2.7 -0.35) | FAIL (1.3-2.7 -0.34 / -0.32) |

- **D7 carries most of the 1.3-2.7 Mpc story.** The gate's model takes its neighbour counts from SLS1, which
  are the host-free lenses' counts. With W10's own recount the 1.3-2.7 Mpc group fits. The 0.5-1.1 Mpc group then
  fails at about 3 sigma.
- These are post hoc and other samples. Grading G11a on another sample is Carl's decision.

## Controls

| control | result |
|---|---|
| K-model (model stage) / K-model2 (grader) | B21's data reproduce FBR1 A2's chi^2 319.0076962027 / 316.8995892535 exactly; every group logA to 0 |
| K-G11c | V3W's A 1.1290 / 1.0347 reproduced |
| K-repro | our stage reproduces KSY1's (DR4.1) and KLG1's (Legacy) per-lens sums: max rel 1.3e-9 / 7.4e-10, zero patterns equal |
| K-m | 1.7e-13 |
| K-cross | chi^2 38.1 / 48, p 0.845 |
| K-rot (rotated ellipticities) | chi^2 57.8 / 48, p 0.156 |
| K-plant (D9 twin, 400 draws) | pass rate 0.710 / 0.730 (line 0.70); the single injected realisation passes |
| K-mutant (gap x10^0.142 planted) | fails in 0.998 of draws (line 0.90); the single realisation fails at +0.126 (4.5 sigma); 0 of 432 model cells rescue it |
| **K-plant-exact** | **FAIL: 0.107 / 0.109 (line 0.03)** |

**Why K-plant-exact failed, and why it matters beyond this lane.**
- The gate's model is not smooth. Neighbours inside r_ta enter as point masses, which gives bumps at about 0.76 Mpc,
  and the profile changes sign beyond 1.4 Mpc in bin 1.
- Averaged over the pairs in a radial bin, the injected profile differs from the model's value at the bin's single
  radius by up to 17 %: bin 1 at 0.76 Mpc (0.835 / 0.834) and 0.5-2.6 Mpc in bins 2-3 (0.85-0.95).
- The plumbing is right: the injection twin and the mutant both behave.
- But the gate's grader compares model point values with binned data in exactly these groups. The same mismatch
  is present in G11a's frozen grade on B21's data. Its size there has not been computed.

## Limits

- Lens photo-z is swept only as a bias. LePhare's REDSHIFT equals ANNz2 (D5), so no independent photo-z exists
  in hand.
- The query margin sliver at 2.2-3 Mpc (R6) and the Om 0.3 vs 0.2793 distance convention in G11c's conversion
  (< 1 %) are stated, not swept.
- KiDS-Legacy re-measures most of KiDS-1000's area, so the two catalogues are not independent.
- The level is fitted per bin (GRADE-S), so this lane tests shape, not absolute amplitude. GRADE-A is information.

## Files

- Scripts: `raw11_model.py`, `raw11_stage.py`, `raw11_merge.py`, `raw11_grade.py`, `raw11_info.py`.
- Outputs: `.out` / `.json` for each; `RAW11.lean`, `RAW11_MUTATE.lean` with their `_lean.out`.
- Staged sums are under the git-ignored `raw/` (about 9 GB, never committed).

Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED.
