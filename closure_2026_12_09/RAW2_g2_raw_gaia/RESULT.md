# RAW2 RESULT: G2 and G15 rebuilt from raw Gaia DR4 astrometry with our own analytic steps

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** finding F14 does not stand: too many chance pairs were taken away; the value rises by about 0.03.

Written 2026-12-09. Criteria `FROZEN_CRITERIA.md` (local a9621ca71c, origin 597881387c, committed alone before any
read); departures D1-D4 in `DEPARTURES.md` (all before any fit). Not blind (the registered gamma-hat was known). By
PRX1 section 2 (a) a DR4-built sample is post hoc: **information only**. Adopts nothing, changes no gate word. kappa = 1/2
and 5.41 FITTED. Footings never pooled.

## 1. Words

| | canonical | alt |
|---|---|---|
| RAW2 gamma-hat (sigma_stat / sigma_sys / sigma_b) | **1.0683** (0.0238 / 0.0242 / 0.0339) | **1.0757** (0.0240 / 0.0231 / 0.0333) |
| (gamma-hat - 1) / sigma_b ; (anchor - gamma-hat) / sigma_b | +2.01 ; +2.74 (anchor 1.1614) | +2.27 ; **+3.48** (anchor 1.1917) |
| **RAW2 label, as frozen** | **UNDECIDED** | **LAW_FIRST_EXCLUDED** |
| robustness of that label (section 3) | holds | **NOT ROBUST**: the controls' own low offset, F1, S1p each undo it |
| controls K1, K2, K4, K5 (gate) / K3 (flag) / MUTATE | all PASS / PASS / BITES | all PASS / PASS / BITES |
| P1, the passing row (1-2 kAU, 5,969 pairs) | kappa_P1 1.0403 +- 0.0050, NEWTON-CONSISTENT | 1.0419 +- 0.0050, NEWTON-CONSISTENT |
| anchor check (G2 kappa 1.030 / 1.029 against kappa_P1) | ANCHOR AGREES | ANCHOR AGREES |
| **G2 (form B as adopted)** | **FAILS, unchanged** | **FAILS, unchanged** |
| **G15** | **CANNOT BE DECIDED WITH DATA IN HAND, unchanged** | same |

Printed beside G2 on alt: the RAW2 label as frozen is the data side of G2-R (LAW_FIRST_EXCLUDED), post hoc on DR4, not
a D15, and not robust. G2's grade itself compares form B's Newtonian prediction with Arm A's band and uses no data
(ASSUMPTIONS_LEDGER section 0); only a registered D15 on the Newton side could retire it (Carl's decision 12-09b).

**Verdict in one line: from raw DR4 rows with every external assumption listed, the wide-binary boost reads
gamma-hat 1.07-1.08, about half the registered 1.14-1.16, sitting between Newton (+2.0 / +2.3 sigma) and the law's band
(-2.7 / -3.5 sigma); neither end is excluded robustly.**

## 2. What moved the number from 1.1375 / 1.1575 (registered) to 1.068 / 1.076

| assumption (ledger item) | flip | canonical gamma-hat | alt gamma-hat | what it shows |
|---|---|---|---|---|
| estimator + companion model (E1, E2, D7) | **F14**: the registered 7,415 pairs through RAW2's estimator | **1.0190** | **1.0379** | on the SAME pairs our estimator reads 0.12 below the registered one: the estimator and its contamination model carry most of the registered excess (as DLC1 found on Devine's pairs) |
| perspective correction (C3) | **F1** off (registered builder) | 1.0918 (+0.024) | 1.0978 (+0.022) | the registered builder's missing perspective term lifts gamma-hat by about 0.02 |
| chance alignments in the model (B4, D7) | F4 off | 1.1005 (+0.032) | 1.1050 (+0.029) | |
| NSS screen (A6) | F9 off | 1.0962 (+0.028) | 1.1097 (+0.034) | |
| companions in the model (D7) | F3 off | 0.9862, kappa at its 1.199 bound | 0.9831, same | NOT CREDIBLE: P1 goes OFF (kappa_P1 1.146 / 1.150) |
| thermal eccentricity (D1) | F5 alpha = 1 | 1.0469 | 1.0597 | data prefer alpha 1.5 (superthermal) |
| kappa from the close pairs (E2) | F6 kappa = kappa_P1 | 1.0537 +- 0.0129 | 1.0576 +- 0.0144 | the tightest reading; Newton +4.2 / +4.0 sigma_stat, anchor -8.3 / -9.3 sigma_stat |
| G-table errors (D8) | F2 | 1.0705 | 1.0740 | no lever |
| RUWE 1.2 / 2.0 (A5) | F7 / F8 | 1.0702 / 1.0742 | 1.0784 / 1.0804 | no lever |
| registered RV screen (B6) | F10 | 1.0655 | 1.0723 | no lever |
| unbound co-moving component | F11 | 1.0696 | 1.0761 | no lever (fraction fitted 0.007 / 0.008) |
| parallax S/N 20, no ipd cut | F12 / F13 | 1.0659 / 1.0794 | 1.0721 / 1.0854 | no lever |

Swept nuisances (sigma_sys): half-ranges canonical / alt: **S1 mass-luminosity slope 0.0217 / 0.0207 (dominant)**, S2 mass
scatter 0.0074 / 0.0023, S8 resolution limit 0.0052 / 0.0057, S4 parallax zero point 0.0040 / 0.0045, S6 inner-period
mean 0.0009 / 0.0048, the rest <= 0.004. The hidden-companion population ranges (S6-S9) move gamma-hat by at most
0.006 because the fitted fraction (f_trip 0.12, fitted with the close pairs in the same likelihood) absorbs them.

## 3. Verifying the alt label as hard as a win

- **Controls read low on both footings.** Planted truth minus recovered: canonical K1 -0.032, K2 -0.038, K3 -0.034,
  K4 -0.018 (mean -0.031); alt -0.022, -0.024, -0.022, -0.016 (mean -0.021). Each passes its frozen line
  (max(3 sigma, 0.02)), but the sign is the same in all eight cells. Corrected by the mean offset (information, not
  a frozen step): canonical 1.0987 (+2.91 sigma_b from Newton, 1.85 from the anchor), alt 1.0968 (+2.91, 2.85): **both
  UNDECIDED.** The alt label's margin over its 3-sigma line is 0.48 sigma_b = 0.016 in gamma, smaller than the offset.
- **Movers on alt (MOVES THE WORD, all CREDIBLE: P1 stays NEWTON-CONSISTENT):** S1p (mass slope +0.15) -> UNDECIDED;
  F1 (perspective off) -> UNDECIDED; F4 (chance off) and F9 (NSS off) -> SCREENED_EXCLUDED.
- **Movers on canonical:** S1m, S2b, F5, F6, F14 -> LAW_FIRST_EXCLUDED (all CREDIBLE); F3 -> LAW_FIRST_EXCLUDED
  (NOT CREDIBLE, P1 OFF).
- So the label sits on a knife edge on both footings: no single listed assumption is safe from moving it, in either
  direction, and the dominant external item is the photometric mass relation (S1).

## 4. Symmetry row (Carl's rule, 11-13)

P1 (1-2 kAU, where every reading gives |gamma - 1| < 0.003) reads kappa_P1 1.040 / 1.042 +- 0.005: photometric masses
about 8 % low or velocities 4 % high at the calibration level, inside the frozen 0.05 allowance. It stays
NEWTON-CONSISTENT under every sweep and flip except S5p (separation slope +0.3: 1.069, P1 OFF) and F3 (companions off:
1.146 / 1.150, P1 OFF). The G2 sample's own kappa (1.030 / 1.029) agrees with it. No mover of G2's label breaks P1
except F3, so the movers are credible as information and none is a rescue: they push both ways.

## 5. Data, pipeline, compute

- R0: release-day `gaiadr4.gaia_source` extract (5,013,512 rows, sha256 2bc0ea72... checked). R1: parallax-pm
  correlations for 36,505 pair stars from ESA's TAP, TRANSPORT IDENTICAL (worst relative difference 0.0). R2 (D3):
  ESA's `all_source_flags.non_single_star` for 105,560 edge stars (46,753 flagged). New downloads 11 MB in total.
- Pairs (primary): 9,625 at 2-30 kAU, 5,969 at 1-2 kAU; expected chance pairs from eight shifted skies; lambda 1.728
  measured from our own pairs. Fitted: alpha 1.5, f_trip 0.126 / 0.124, kappa 1.030 / 1.029.
- 78 runs (39 per footing), 2.9 CPU-hours over four workers, `nice 10`, each checkpointed. Lean: `RAW2.lean` exit 0,
  `RAW2_MUTATE.lean` exit 1.
- Files: `raw2_words.out` (every number above), `raw2_result.json`, `runs/*.json`, scripts `raw2_*.py`, `run_all.sh`.
  Raw data and work arrays are git-ignored (`raw/`, `work/`).

## 6. Disclosures

- Not blind; post hoc on DR4; information only (PRX1 2 (a)).
- D1 (depth-aware parallax test, mirrored), D2 (shifted skies skip real neighbours), D3 (the criteria's R2 file was
  the NSS query list, not hits; replaced by ESA's summary flag after pair counts only were seen), D4 (R1 scope).
- The NSS flag is ESA's summary flag, broader than the registered 16-table placement; F9 brackets it.
- The companion model's removal by RUWE is an approximation (per-transit error 5.9 sigma_parallax); NSS removal is
  not mirrored in the mocks.
- The control offset (section 3) is reported, not corrected inside the frozen word.
- Mass relation (Banik+2024 eq. 6) stays EXTERNAL; no extinction.

Changes no gate word. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
