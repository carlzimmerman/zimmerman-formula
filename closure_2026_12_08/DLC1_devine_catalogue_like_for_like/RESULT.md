# DLC1 result: our frozen estimator on Devine's published DR4 wide-binary catalogue

Information only. Adopts nothing and changes no gate word: G2 stays FAILS and G15 stays CANNOT BE DECIDED WITH DATA IN HAND. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Not blind.

- Criteria: `FROZEN_CRITERIA.md` (e518689725), committed before the download.
- Departures D1-D7: `DEPARTURES.md`. The main ones: v_perp taken from his `v_2d_kms`; K2 failed by kappa absorption and a shaped plant was added.
- Data: Zenodo 24903799, zip sha256 03d751b5…f1f7a, file `wave7A_dr4_wide_binaries_catalog.csv` (sha256 ecd530b4…). The data are not committed.

## The word (D1, both footings)

**HIS ESTIMATOR CARRIES THE DIFFERENCE** (canonical and alt). Lean `DLC1.lean` exits 0; `DLC1_MUTATE.lean` exits 1.

In plain words: inside our frozen domain, his own Tier 1 pairs give the same answer as ours when run through our frozen estimator. 4,132 pairs, 79 % of them already in our sample, give gamma-hat **1.1700 +- 0.0500** (canonical) and **1.1625 +- 0.0525** (alt). That is 0.7 / 0.1 sigma from our registered 1.1375 / 1.1575, and 3.4 / 3.1 sigma_fit from Newton.

So his Newtonian reading does not come from a cleaner set of pairs in this domain. It comes from his estimator, or from his pairs outside our domain. That second part is **not tested** here, because our frozen model population only covers 2-30 kAU (see the scope note below).

## Rows

| row | what | N | canonical | alt |
|---|---|---|---|---|
| K1 | our registered 7,416 | 7,416 | 1.1375 +- 0.0475 (PASS) | 1.1575 +- 0.0488 (PASS) |
| **D1** | his Tier 1 inside our domain | 4,132 | **1.1700 +- 0.0500** | **1.1625 +- 0.0525** |
| D0 | his Tier 0 (= D1, D3) | 4,132 | same as D1 | same |
| D3 | his Tier 3 "fiducial" | 1,420 | 1.0925 +- 0.1200 | 1.0325 +- 0.0925 |
| D4 | his Tier 4 "platinum" | 285 | NOT EVALUABLE (N < 1,000) | |
| O | D1 pairs also in ours | 3,256 | 1.1250 +- 0.0688 | 1.0750 +- 0.0650 |
| H | D1 pairs not in ours | 876 | NOT EVALUABLE (N < 1,000) | |
| U | ours not in D1 | 4,160 | 1.0950 +- 0.0513 | 1.1500 +- 0.0563 |
| U30 | ours with ṽ < 3.0 (D2) | 7,415 | 1.1375 +- 0.0463 | 1.1500 +- 0.0488 |
| K2 | D1, every v x 1.10 | 4,132 | 1.1700 (FAIL: absorbed by kappa) | 1.1625 (FAIL) |
| K2b | D1, deep pairs v x 1.10 (D7) | 4,132 | 1.3450 (BITES) | 1.3475 (BITES) |
| K2b mutant | x 1.00 | 4,132 | DOES NOT BITE | DOES NOT BITE |

- K3, the mapping check on 3,257 shared pairs, reads "mapping consistent". Median fractional differences from our values: sep 0.11 %, v_perp 0.89 %, M_tot 0.004 %.
- Domain cut flow: 17,241 rows; 6,600 at 2 < s < 30 kAU; 4,805 at |b| > 15; 4,132 at G < 17 both.
- D3 is lower (1.09 / 1.03), but with 1,420 pairs its sigma_fit is 0.09-0.12. It sits within 0.6 / 1.4 sigma of D1 and is information only.

## Scope, stated against the word

- **What is shown.** Applying his multiplicity cleaning to pairs in our domain does not move our estimator's answer. This agrees with TWV1, now on his own pair list.
- **What is not shown.**
  - 10,641 of his 17,241 pairs (62 %) lie outside 2-30 kAU, and a further 1,795 at |b| < 15 deg. Our frozen model population does not cover them, so this lane cannot say whether those pairs, or his estimator, carry his Newtonian alpha_grav.
  - His Tier 1 alpha_grav (+0.076 +- 0.055) and our gamma-hat are different statistics; no conversion between them was attempted.
  - H (876 pairs) and D4 (285) are below the 1,000-pair line.
- **What the word does not judge.** It is not a judgment on his estimator's correctness. The record's own concerns about our estimator are on file: ARA5's flat-offset reading and sigma_sys.

## Files

- `dlc1.py`: build, fits, words.
- `dlc1_build.json`: counts, K3, sha256s.
- `dlc1.json` and `dlc1_MUTATE.json`: words.
- `dlc1_words.out`.
- `dlc1_k2b.py` and its outputs `dlc1_K2b_*.json`, `dlc1_k2b*.out`.
- `rows/*.fit.json` and `rows/*.pipeline.log`. The row CSVs are not committed; they are derived from his data and rebuilt by `--build`.
- `dlc1_lean.py`, `DLC1.lean`, `DLC1_MUTATE.lean` and their `.out` files.
- `dlc1_mapping.json`: written from the dictionary before any value was read.
