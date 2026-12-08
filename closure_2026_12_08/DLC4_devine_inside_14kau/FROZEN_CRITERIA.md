# DLC4 frozen criteria: Devine's DR4 Tier 1 pairs cut to 2-14 kAU through our estimator, model cut to match

**Status.** Committed alone, before any DLC4 script, mock or number, and before any real pair is read through the cut.

- **Opened after** DLC1 (origin 13f824920d), EBM2 (origin 0325d80bfc) and EBM3 (origin f88eeea582). EBM2's post hoc
  row and EBM3's post hoc cold population both put the excess in the widest bin, 14-30 kAU; inside 14 kAU his core
  median is flat to about 2 %, where the registered boost would show 5-9 %.
- **Post hoc, not blind.** DLC1's 1.1700 / 1.1625, EBM2's and EBM3's post hoc readings are known. The by-hand guess is
  in section 8.
- **Information only.** Adopts nothing and changes no gate word. G2 stays FAILS and G15 stays CANNOT BE DECIDED.
  Not a registered result; the registered DR4 fit and the registered 7,416 pairs are not touched (no screen, no score).
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 9.3603e-11, alt 1.1312e-10 (the frozen pipeline's
  A0_CAN / A0_ALT constants are used as they stand, as in DLC1-3).
- **No fetch.** His catalogue is the copy DLC1 / DLC2 pinned (Zenodo 24903799, catalogue sha256 ecd530b4...).

## 1. Question

Does our frozen estimator, on his Tier 1 pairs cut to **2-14 kAU**, read Newton or the registered boost?

## 2. The one change

The frozen estimator's model population (`make_population`) simulates projected separations 2-30 kAU. DLC4 sets its
**upper separation limit to smax = 14 kAU** (`make_population(..., smin_kAU=2, smax_kAU=14)`), the same way DLC2
moved the lower limit. That is the only change. Everything else is the frozen pipeline's own: mass and eccentricity
priors, a^-1.6 law (its semi-major-axis range follows smax as written in the function), Gaia noise, EDGES, VTCAP 6,
MINBIN 80, the kappa anchor (log y >= 0.5), `model_medians`, `bin_medians` (boot 200), `fit_gamma`, `GRID`.

The pipeline (`prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`) is imported only after its sha256 matches
`7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9`. The standalone path is DLC2's (`dlc2.py`:
`master`, `his_rows`, `fit`), copied, not edited. Model masters: 3 million draws each, seed 20261218.

## 3. Rows (his Tier 1 with DLC1's non-separation domain cuts: |b| > 15, G < 17 both, parallax S/N >= 40 both, 0.464 < M_tot < 4.31, d < 250)

| row | separations | model | role |
|---|---|---|---|
| **C14** | 2-14 kAU | smax 14 | **primary** |
| D1 | 2-30 kAU | frozen (smin 2, smax 30) | reference; control K0 |
| W | 14-30 kAU | smin 14, smax 30 | information only, **no word**: no pair reaches the anchor bins there, so kappa cannot be anchored (the frozen code falls back to a free kappa, which is degenerate with gamma) |

## 4. Planted lines under the same cut (three seeds each)

Mocks from EBM1's own generator (`ebm1.py` `make_mock`, imported after its sha256 is recorded; no companions, f_h = 0),
truths N = 1.00, B_can = 1.1375 (canonical a0), B_alt = 1.1575 (alt a0). Seeds 4401, 4402, 4403, the same three seeds
for every truth (paired orbits). Each mock is cut to 2-14 kAU and 0.464 < M_tot < 4.31 and fitted through the same
standalone path with the smax 14 model.

- **L_N(f)**: three-seed mean of planted Newton fitted on footing f.
- **L_B(f)**: three-seed mean of the planted boost of footing f (B_can on canonical, B_alt on alt), fitted on footing f.
- Line standard errors (seed scatter / sqrt 3) are printed. They do not enter the word.

## 5. Controls

- **K0.** D1 through the standalone path lies within 1 sigma_fit of DLC1's 1.1700 / 1.1625 (as DLC2 C1 and DLC3 K1).
  If K0 fails, both words are NOT EVALUABLE.
- **K1, injection gate (per footing).** From each line's mocks, one random subsample of C14's real pair count per seed
  is fitted. PASS if (a) the three-seed mean recovered at each truth lies within max(2 sigma, 0.02) of the planted
  truth, sigma = mean sigma_fit of the three subsample fits (the pipeline's own gate rule), and (b) the lines are
  separable at C14's size: **L_B - L_N > 2 s**, s = C14's sigma_fit. If K1 fails, the word is **CANNOT TELL**.
- **K2.** C14's kappa inside the frozen window (0.95, 1.05). Outside: SYSTEMATIC-LIMITED is printed beside the word.
- **MUTATE** (`DLC4_MUTATE=1`): the real C14 pairs' v-tilde is multiplied by the planted boost of the footing,
  gamma_of_y(y_proj, ginf, y_extN(a0)) with ginf 1.1375 / 1.1575, y_proj taken for the true y (the shortcut stated).
  The mutant must change the word. If it does not, RESULT says MUTATE DID NOT BITE beside the word.
- **Lean.** `DLC4.lean` re-derives each footing's word with decide from integer (x 1e-4) copies of g, s, L_N, L_B and
  the K1 bit; exit 0. `DLC4_MUTATE.lean` claims the next word code; exit 1.

## 6. Words (C14, per footing; g, s = C14's gamma-hat and sigma_fit)

| word | condition |
|---|---|
| **WIDEST BIN CARRIES THE READING** | \|g - L_N\| <= 2s and L_B - g > 2s |
| **BOOST PRESENT INSIDE 14 kAU** | \|g - L_B\| <= 2s and g - L_N > 2s |
| **CANNOT TELL** | anything else, or K1 fails |
| **NOT EVALUABLE** | K0 fails, or C14 has fewer than 1,000 pairs |

Information row W: gamma-hat, sigma_fit, kappa and bin counts printed, no word.

## 7. What DLC4 does not do

- It does not model close-pair astrometry, companions, or a separation-dependent companion fraction.
- It does not judge his estimator or his headline number.
- It does not touch the registered 7,416 pairs, the DR4EA1 fetch, or any gate word.

## 8. By hand, before any number

Cutting at 14 kAU removes most of the deepest bins (log y < -0.8 needs the widest pairs), so sigma_fit should grow a
lot, perhaps to 0.08-0.12. If L_B - L_N is about 0.14, K1(b) may fail and the word would be CANNOT TELL. If the excess
really sits in 14-30 kAU, g should come down toward 1.0-1.05. My guess: CANNOT TELL on both footings, with g near
1.05. This is a guess, not a prediction.
