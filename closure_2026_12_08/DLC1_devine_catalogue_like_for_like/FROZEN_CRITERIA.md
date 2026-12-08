# DLC1 frozen criteria: our frozen wide-binary estimator on Devine's published DR4 pair catalogue

**Status.** Committed alone, before Zenodo record 24903799's data zip is downloaded or opened, and before any DLC1 script or number exists. Opened on Carl's words "Yes, download it", which answered the question "Should I download Devine's 28 MB catalogue from Zenodo and open that lane?". Information only. Adopts nothing and changes no gate word: G2 stays FAILS and G15 stays CANNOT BE DECIDED WITH DATA IN HAND whatever DLC1 finds. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Not blind: the by-hand expectation is stated in section 7.

## 1. Question

Devine (Zenodo 24904470) reports that DR4 wide binaries are Newtonian: alpha_grav +0.076 +- 0.055 on his Tier 1. Our registered fit gives gamma-hat 1.1375 +- 0.0475 (canonical) and 1.1575 +- 0.0487 (alt) on 7,416 pairs. TWV1 showed the 19-table companion veto does not account for the difference.

**Does the difference come from his pair selection or from his estimator?** We answer this by running our frozen estimator, unchanged, on his pairs.

## 2. Inputs

- **Data.** Zenodo record 24903799, file `gaia_dr4_compendium_v1.0_data.zip` (28,076,034 bytes, per the record's listing).
  - It is stored outside git, at `closure_2026_12_08/DLC1_devine_catalogue_like_for_like/data/` (excluded locally).
  - Its sha256 is recorded on download.
  - It is unpacked with Python's zipfile into its own empty directory. Nothing inside it is executed.
  - Only CSV / JSON / Markdown files are read, and only as data.
- **Estimator.** `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`, sha256 `7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9`, run unchanged through VET1's child-fit path (`closure_2026_12_01/VET1_dr4_information_vetoes/vet1_rows.py`, `run_fit_on`). This is the same path TWV1 used.
- **Reference.** Our registered catalogue `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` (7,416 pairs).

## 3. Mapping his pairs to the estimator's five columns

The estimator reads `sep_kAU`, `v_perp_kms`, `M1_msun`, `M2_msun` and `d_pc`.

**Computed, the primary path**, used whenever his tables give per-star astrometry:
- `d_pc` = 1000 / mean parallax (mas). Use his parallax column as published (no bias correction), as our registered build did.
- `sep_kAU` = angular separation (arcsec) x d_pc / 1000. The separation comes from the two stars' positions if given, otherwise from his angular-separation column.
- `v_perp_kms` = 4.74047 x |delta mu| (mas/yr) x d_pc / 1000.
- `M1`, `M2`: the pipeline's own `mass_of_MG` applied to M_G = G + 5 log10(parallax_mas / 100). M_G is clipped by that function's own range, as in the registered build.

**His own derived columns, the fallback**, used for any of the five quantities that cannot be computed. Each one is listed in DEPARTURES.md and the result names the path used.

If neither path gives a quantity, the lane reads **NOT EVALUABLE (COLUMNS)**.

Before any fit, the column choice is written to `dlc1_mapping.json` from the data dictionary alone: names, units and descriptions, with no numbers looked at.

## 4. Domain

The registered pipeline's frozen cuts are applied where his columns allow:
- 2 < s < 30 kAU
- d < 250 pc
- 0.464 < M_tot < 4.31 Msun
- |b| > 15 deg
- G < 17 for both stars
- parallax S/N >= 40 for both stars

His own tier flags decide everything else: RUWE, multiplicity and chance alignment. A cut that cannot be applied is listed in DEPARTURES.md, not replaced.

## 5. Rows (each fitted on both footings)

| row | what | role |
|---|---|---|
| **D1** | his Tier 1 (the multiplicity-cleaned tier), inside section 4's domain | **primary** |
| D0 | his Tier 0 (RUWE < 1.4), inside the domain | information |
| D3, D4 | his Tier 3 / Tier 4, if flagged and N >= 1,000 | information |
| O | pairs in both D1 and our 7,416 (matched on the unordered source_id pair) | information |
| H | D1 pairs not in our 7,416 | information |
| U | our 7,416 pairs not in D1, from our own CSV | information |

Counts are printed for every row. A row with N < 1,000 prints NOT EVALUABLE and is not fitted.

## 6. Words (D1 only, per footing)

Definitions: g = gamma-hat, s = sigma_fit of D1, ref = 1.1375 (canonical) / 1.1575 (alt).

| word | condition |
|---|---|
| **HIS SELECTION CARRIES THE DIFFERENCE** | \|g - 1\| <= 2s and ref - g >= 2s |
| **HIS ESTIMATOR CARRIES THE DIFFERENCE** | \|g - ref\| <= 2s and g - 1 >= 2s |
| **CANNOT TELL** | anything else (both or neither condition met) |
| **NOT EVALUABLE** | D1 has N < 1,000, the columns are missing, or the data cannot be read |

The O, H and U rows say where in the sample any difference sits. They carry no word.

## 7. By hand, before the data

His Tier 1 has 17,229 pairs. Our sigma_fit at 7,416 pairs is 0.048, so after domain cuts we expect sigma_fit around 0.03 to 0.04. Either clean word would then be reachable. I expect CANNOT TELL or SELECTION, since TWV1's IPD row already moved gamma-hat to 1.08 / 1.10. This is a guess, not a prediction.

## 8. Controls

- **K1.** Our registered CSV through the same child-fit path reproduces 1.1375 / 1.1575 to the printed 4 decimals.
- **K2 (planted).** D1 with every v_perp multiplied by 1.10 must raise gamma-hat by more than 2s on both footings, showing the estimator responds on his pairs.
- **K3.** The mapping is checked on our own catalogue. Where his file shares pairs with ours (row O), our sep_kAU and v_perp_kms are compared with the values computed from his columns. A median absolute fractional difference above 5 % in either is printed as a MAPPING WARNING, not tuned.
- **Lean.** `DLC1.lean` re-derives each footing's word with decide from integer (x 1e-4) twins of g, s and ref; it must exit 0. `DLC1_MUTATE.lean` changes one inequality and must exit 1.

## 9. What DLC1 does not do

- It does not judge his estimator or claims.
- It does not re-cut our sample.
- It does not refit with any parallax-bias correction; DR4PZ1 covers that.
- It does not change the registered result.
- It makes no further fetch beyond this one zip.
