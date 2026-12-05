# "The Question Is γ": the Python files and data behind the explainer

This archive goes with the explainer "The Question Is γ: what Gaia DR4 wide binaries can and cannot yet say"
(2026-12-05, cc-by-4.0). The explainer makes no new measurement: every data number in it is quoted from the project's
committed files, and the simulation is a TOY. The registered Gaia DR4 wide-binary label is **UNDECIDED on both
footings** (canonical and alt, never pooled). Post hoc results are information only.

## What you can run (Python 3, numpy and matplotlib only; no network; nothing outside this folder)

| command | what it does |
|---|---|
| `python3 gamma_toy.py` | the TOY: 20,000 mock wide binaries per case (Newton; a planted boost of 1.17; Newton with a quarter of the pairs hiding a companion 10-300 AU from its star, never more than a tenth of the wide orbit). Prints its known answers; writes `data/toy_*.csv` and `toy_known_answers.out`. |
| `python3 gamma_from_pairs.py --check` | known answers of the simple γ estimator on the toy's mock tables (it must recover the toy's truth). |
| `python3 gamma_from_pairs.py data/toy_pairs_boost.csv` | γ per separation bin, with a bootstrap error, for any pair table in the format below. Writes `work/gamma_bins_<file>`. |
| `python3 gex1_charts.py` | redraws the five charts from `data/*.csv` only, into `charts/`. |

These three need more than this archive, and are included so you can read how the explainer was made:

- `gex1_sources.py` **needs a copy of the project's repository**: it reads every quoted number from the committed files at
  a pinned commit and writes `data/facts.json` (the exact source text, `path:line` and commit of each number) and the
  chart tables.
- `gex1_build.py` **needs the project's TeX set-up** (tectonic with its cache) and the chart PDFs: it builds the PDF.
- `gex1_audit.py` **needs the project's repository and the built PDF**: it checks the explainer's numbers and words.

## What is a toy and what is the record's

- **TOY** (`gamma_toy.py`, `data/toy_*.csv`, Chart 2 and the toy paragraph of section 4): for understanding only. Not the
  project's pipeline; none of its numbers is a result. Its companion settings were chosen to make the effect visible.
  It assumes thermal eccentricities (f(e) = 2e).
- **Simplified estimator** (`gamma_from_pairs.py`): not the registered pipeline, and it will not reproduce the registered
  numbers (no noise model, no selection cuts, no companion model, no perspective correction). The result depends on the
  assumed eccentricity distribution (thermal here); the project found that flat versus thermal moves its excess statistic
  r_b by about 0.12 (lane DR4SX1).
- **The record's numbers** (every other number in the explainer): quoted, with their source in `data/facts.json`.

## The charts

| chart in the explainer | file | from |
|---|---|---|
| Chart 1, γ with the registered band, one row per footing | `charts/chart1_headline` | `data/c1_headline.csv` |
| Chart 2, the toy's speed-ratio distributions (TOY) | `charts/chart2_toy` | `data/toy_hist.csv` |
| Chart 3, the seven separation bins, Newton + noise, one constant and the registered unscreened law per footing | `charts/chart3_separation` | `data/c5_bins.csv`, `data/c5_constant.csv` |
| Chart 4, the excess by mass half and RUWE third | `charts/chart4_splits` | `data/c2_splits.csv` |
| Chart 5, counting limit against companion bias; the per-pair companion model on mock skies | `charts/chart5_precision` | `data/c4_precision.csv`, `data/c4_mock_skies.csv` |

## Pair table format (for `gamma_from_pairs.py`)

One row per pair, CSV with header: `sep_arcsec` (angle between the stars, arcsec), `parallax_mas` (parallax,
milliarcseconds), `pmra_rel_masyr`, `pmdec_rel_masyr` (proper motion of star 2 minus star 1, mas/yr), `mass1_msun`,
`mass2_msun` (solar masses).

**Building such a table from the public Gaia archive, in words.** Select stars with good parallaxes (for example
parallax over error above 40) within a few hundred parsecs, brighter than some magnitude limit, with a good single-star
fit (RUWE below 1.4). Find pairs whose two parallaxes agree within their errors and whose projected separation (angle
divided by parallax) is 2,000 to 30,000 AU. Remove pairs in crowded fields where chance alignments are likely. Estimate
each star's mass from its absolute magnitude, corrected for dust extinction, with a main-sequence mass-luminosity
relation. Write the columns above. An example first query, in ADQL, as text only: **NOT RUN HERE** (check the DR4 table
and column names against the archive's schema; a query this large should be an asynchronous job).

    -- NOT RUN HERE
    SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, ruwe
    FROM gaiadr4.gaia_source
    WHERE parallax > 4 AND parallax_over_error > 40 AND ruwe < 1.4 AND phot_g_mean_mag < 17

A table built this way, read by this simple script, is not the registered measurement.

## Sources

Every quoted number's file and line is in `data/facts.json`. Published notes: DR4FIRST1 "Gaia DR4: first measurements,
registered and post hoc", DOI 10.5281/zenodo.24808043; DR4XA1 "What Carries the Gaia DR4 Wide-Binary Excess? ...",
DOI 10.5281/zenodo.24798824; WBD1 "Gaia DR4 Wide Binaries: at Matched Acceleration ...", DOI 10.5281/zenodo.24848142.
Registered DR4 results: DOI 10.5281/zenodo.24763220.

Project bookkeeping line: kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
