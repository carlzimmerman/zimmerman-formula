# DLC4: Devine's DR4 Tier 1 pairs cut to 2-14 kAU, through our estimator (RESULT)

**CANNOT TELL, both footings: inside 14 kAU his pairs read 1.1250 +- 0.0775 (canonical) and 1.0975 +- 0.0687 (alt), between the planted Newton line (1.0058 / 1.0142) and the planted boost line (1.1450 / 1.1733) and within 2 sigma_fit of both.**

Criteria: `FROZEN_CRITERIA.md`, committed alone before any script, mock or number. Post hoc, not blind. No new fetch
(the catalogue is DLC1's Zenodo 24903799 copy, sha256 ecd530b4...). One graded run plus its MUTATE twin. Information
only; adopts nothing; changes no gate word. G2 stays FAILS and G15 stays CANNOT BE DECIDED. kappa = 1/2, 5.41 FITTED.
Footings never pooled. The registered 7,416 pairs were not touched.

## Word

| | canonical | alt |
|---|---|---|
| C14 (2-14 kAU, model smax 14), N 3,668 | 1.1250 +- 0.0775, kappa 0.9822 | 1.0975 +- 0.0687, kappa 0.9903 |
| planted Newton line L_N (3 seeds, about 25,500 pairs each) | 1.0058 (se 0.0058) | 1.0142 (se 0.0058) |
| planted boost line L_B (1.1375 / 1.1575) | 1.1450 (se 0.0095) | 1.1733 (se 0.0071) |
| C14 above L_N | +0.119 = 1.5 sigma | +0.083 = 1.2 sigma |
| C14 below L_B | -0.020 = 0.3 sigma | -0.076 = 1.1 sigma |
| K1 separability: L_B - L_N vs 2s | 0.139 vs 0.155: **FAIL** | 0.159 vs 0.137: PASS |
| **Word** | **CANNOT TELL** (K1) | **CANNOT TELL** (inside 2 sigma of both lines) |

What the numbers say:
- On canonical, a row of this size cannot separate the two truths at 2 sigma at all. The reading sits nearer the boost line.
- On alt, the row could separate them, but the reading falls between the lines.
- Cutting the widest bin away moves our reading down by 0.035 on canonical and 0.050 on alt from the same-path D1. That is less than one sigma_fit of C14. So the cut neither shows that the 14-30 kAU bin carries the reading nor shows the boost inside 14 kAU.

## Rows and controls

| row | N | canonical | alt |
|---|---|---|---|
| D1 (2-30 kAU, frozen model, same standalone path) | 4,132 | 1.1600 +- 0.0525 | 1.1475 +- 0.0512 |
| W (14-30 kAU, model smin 14; info, no word) | 464 | 1.5000 +- 0.2775, kappa 0.784 (grid edge) | 0.9000 +- 0.3000, kappa 1.266 (grid edge) |

- **K0** PASS on both footings. D1 is 1.1600 / 1.1475 against DLC1's 1.1700 / 1.1625, within 1 sigma_fit. The differences come from the standalone path's own model draw, as in DLC2 and DLC3.
- **K1 recovery** PASS at both truths on both footings, with three subsamples at C14's N of 3,668.
  - Canonical: Newton 1.0392 +- 0.055; boost 1.1192 +- 0.062.
  - Alt: Newton 0.9875 +- 0.055; boost 1.1925 +- 0.067.
  - Tolerance max(2 sigma, 0.02).
- **K1 separability:** FAIL on canonical, PASS on alt (table above).
- **K2:** kappa is inside (0.95, 1.05) on both footings.
- **Deep bins:** C14 fills 5 of the 8 bins. Bin counts:
  - canonical: 0, 1, 29, 232, 406, 779, 1369, 852;
  - alt: 0, 4, 63, 302, 454, 793, 1417, 635.
  - The three deepest bins fall below MINBIN 80 under the cut, and sigma_fit grows from 0.05 to 0.07-0.08.
- **W:** about 464 pairs, with no anchor bin. Kappa runs to the grid edges (degenerate free-kappa fallback), as the criteria expected. Nothing is read from it.
- **MUTATE** (the real C14 v-tilde times the planted boost of each footing):
  - Canonical reads 1.2900 +- 0.0887. The word stays CANNOT TELL, because the canonical row cannot separate the two truths at all: **MUTATE DID NOT BITE** on canonical.
  - Alt reads 1.2600 +- 0.0787, and the word changes to BOOST PRESENT INSIDE 14 kAU: **MUTATE BITES** on alt.
- **Lean:** `DLC4.lean` exit 0; `DLC4_MUTATE.lean` exit 1.

## Reading

- The question "Newton or boost inside 14 kAU" is not settled by our estimator on his pairs. The cut removes the deepest acceleration bins (three fall below MINBIN) which carry most of the estimator's leverage.
- What is left reads 1.10-1.13. That is above Newton by 1.2-1.5 sigma and below or at the boost by 0.3-1.1 sigma.
- It does not support the reading that the widest bin alone carries the excess. It does not show the boost inside 14 kAU either.
- By-hand guess (section 8): CANNOT TELL with g near 1.05. The word was right; g came out higher than guessed (1.10-1.13).
- Departures: none.

## Files

- `dlc4.py`: sha-checked imports of the frozen pipeline (via `dlc2.py`) and of `ebm1.py`.
- Outputs: `dlc4.json`, `dlc4.out`, `run_dlc4.txt`, `dlc4_MUTATE.json`, `dlc4_MUTATE.out`, `run_dlc4_MUTATE.txt`.
- Lean: `dlc4_lean.py`, `DLC4.lean`, `DLC4_MUTATE.lean`, `DLC4_lean.out`, `DLC4_MUTATE_lean.out`.
