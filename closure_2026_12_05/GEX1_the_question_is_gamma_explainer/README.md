# GEX1: "The Question Is γ" (an explainer with charts and runnable Python)

**DRAFT, NOT PUBLISHED.** Nothing in this folder has been uploaded anywhere. Zenodo has never been contacted from this
kit and no token has been read. Publishing is the owner's act and needs his separate word, recorded as described below.
This line changes only when a receipt `GEX1_record.json` exists.

**What it is.** A short explainer for a curious non-specialist: what γ is (the speed of a wide binary star pair divided
by the speed Newton's gravity predicts), why it is the question for this project, what the registered Gaia DR4 reading
was (the label is **UNDECIDED on both footings**), what the post hoc follow-up work found (information only), the two
readings at equal strength (a real boost; Newtonian pairs with hidden companions and other contamination), and what
would decide it. Explainer, no new measurement: every data number is quoted from the project's committed files, and
the simulation is a TOY.

- The explainer: `GEX1_the_question_is_gamma_2026.pdf` (7 pages, 5 charts), built from `GEX1_the_question_is_gamma_2026.tex`.
- Date 2026-12-05. Licence cc-by-4.0. Author block, licence and Gaia acknowledgement as the published note WBD1 prints them.

## Run it yourself

Everything except `gex1_sources.py` runs with Python 3, numpy and matplotlib only, from inside this folder, with no
network and no file outside the folder.

| command | what it does |
|---|---|
| `python3 gamma_toy.py` | the TOY: 20,000 mock wide binaries per case (Newton; a planted boost of 1.17; Newton with half the pairs hiding a companion). Prints its known answers and writes `data/toy_*.csv` and `toy_known_answers.out`. |
| `python3 gamma_from_pairs.py --check` | known answers of the simple γ estimator on the toy's mock tables (it must recover the toy's truth). Writes `gamma_from_pairs_check.out`. |
| `python3 gamma_from_pairs.py data/toy_pairs_boost.csv` | γ per separation bin, with a bootstrap error, for any pair table in the format below. Writes `work/gamma_bins_<file>`. |
| `python3 gex1_charts.py` | draws the five charts from `data/*.csv` only, into `charts/` (PDF for the explainer, PNG for a quick look). |
| `python3 gex1_sources.py` | needs the repository: reads every data number from the committed files at a pinned commit and writes `data/facts.json` and the chart tables. |
| `python3 gex1_build.py` | builds the PDF with tectonic from its local cache (network denied), the Zenodo metadata, the archive and its manifest; ends `BUILD: FINAL`. |
| `python3 gex1_audit.py` and `python3 gex1_audit.py --twin` | the audit (`gex1_audit.out`) and its planted-error twins (`gex1_audit_twins.out`). |
| `python3 GEX1_publish_refusal_test.py` | shows that `GEX1_publish.py` refuses without the owner's recorded decision (`GEX1_publish_refusal_test.out`). |

The full chain, from the repository root's folder `closure_2026_12_05/GEX1_the_question_is_gamma_explainer/`:

    nice -n 17 python3 -B gex1_sources.py && nice -n 17 python3 -B gamma_toy.py && nice -n 17 python3 -B gamma_from_pairs.py --check \
      && nice -n 17 python3 -B gex1_charts.py && nice -n 17 python3 -B gex1_build.py && nice -n 17 python3 -B gex1_audit.py \
      && nice -n 17 python3 -B gex1_audit.py --twin; nice -n 17 python3 -I -B GEX1_publish_refusal_test.py

(The twins run is expected to exit 0 only when every twin bites.)

## The charts (numbered as they appear in the explainer)

| chart | file | what it shows | from |
|---|---|---|---|
| Chart 1 | `charts/C1_headline.pdf` | γ on a number line: Newton at 1, the registered band of the unscreened law, and the registered DR4 value with its total error, one row per footing (never pooled) | `data/c1_headline.csv` (the record) |
| Chart 2 | `charts/C3_toy_lookalikes.pdf` | the distribution of the speed ratio for toy Newtonian pairs, toy pairs with a planted boost and toy Newtonian pairs with hidden companions: why the two readings look alike | `data/toy_hist.csv` (TOY) |
| Chart 3 | `charts/C5_separation_bins.pdf` | the excess r_b in the seven separation bins, with the Newton + noise prediction and one constant for all bins (post hoc) | `data/c5_bins.csv`, `data/c5_constant.csv` (the record) |
| Chart 4 | `charts/C2_contamination_clues.pdf` | the excess split by mass half and by RUWE third (post hoc) | `data/c2_splits.csv` (the record) |
| Chart 5 | `charts/C4_precision_vs_bias.pdf` | the counting limit against the companion bias; what the per-pair companion model does on mock skies (post hoc, mock skies) | `data/c4_precision.csv`, `data/c4_mock_skies.csv` (the record) |

The file names keep the brief's ids (C1 to C5); the explainer numbers the charts in reading order.

## What is a toy and what is the record's

- **TOY** (`gamma_toy.py`, `data/toy_*.csv`, Chart 2, the toy paragraph of section 4): for understanding only. It is
  not the project's pipeline and none of its numbers is a result. Its companion settings (half the pairs, companion
  mass 0.05 to 0.4 of the host, orbit 100 to 3,000 AU) were chosen to make the effect visible.
- **Simplified estimator** (`gamma_from_pairs.py`): not the registered pipeline and it will not reproduce the
  registered numbers (no noise model, no selection cuts, no companion model, no perspective correction). The registered
  pipeline and its release-day run live in the repository under `dr4_push_2026_11_05/` (release-day folder
  `dr4_push_2026_11_05/DP3_release_day/`).
- **The record's numbers** (every other number in the explainer): read by `gex1_sources.py` from committed files at a
  pinned commit; `data/facts.json` gives for each the exact source text, `path:line`, the commit and whether that commit
  is on the public branch (`origin/main`) or local (`HEAD`). In this build every source file was read at origin/main.

## Pair table format (for `gamma_from_pairs.py`)

One row per pair, CSV with header: `sep_arcsec` (angle between the stars, arcsec), `parallax_mas` (parallax,
milliarcseconds), `pmra_rel_masyr`, `pmdec_rel_masyr` (proper motion of star 2 minus star 1, mas/yr), `mass1_msun`,
`mass2_msun` (solar masses).

**Building such a table from the public Gaia archive, in words.** Select stars with good parallaxes (for example
parallax over error above 40) within a few hundred parsecs and a good single-star fit (RUWE below 1.4). Find pairs whose
two parallaxes agree within their errors and whose projected separation (angle divided by parallax) is 2,000 to 30,000
AU. Remove pairs in crowded fields where chance alignments are likely. Estimate each star's mass from its absolute
magnitude with a main-sequence mass-luminosity relation. Write the columns above. An example first query, in ADQL, is
given here as text only: **NOT RUN HERE** (the DR4 table and column names must be checked against the archive's schema).

    -- NOT RUN HERE
    SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, ruwe
    FROM gaiadr4.gaia_source
    WHERE parallax > 4 AND parallax_over_error > 40 AND ruwe < 1.4

A table built this way, read by this simple script, is not the registered measurement.

## Sources (every data number; see `data/facts.json` for path:line)

- Registered DR4 reading: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out`; results
  record DOI 10.5281/zenodo.24763220; `closure_2026_12_03/GAIA_DR4_VERDICT_PAGE_2026-12-03.md`.
- Registered band: `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md`.
- Screened prediction: `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md`, `covariant_push_2026_10_22/C6_literal_cassini/README.md`.
- Post hoc lanes: `closure_2026_12_03/ARA5_dr4_shape_test/`, `DR4NZ1_noise_inflation/`, `DR4HC1_hidden_companion_diagnostics/`,
  `DR4SX1_rb_outside_2_30_kau/`; `closure_2026_12_04/DR4FA2_near_far_difference_replication/`, `DR4TD2_matched_distance_profile/`,
  `DR4PG1_most_precise_gamma/` (every word NO WORD; its γ values are not printed), `DR4PG2_per_pair_companion_likelihood/` (NO WORD).
- Published notes: DR4FIRST1 "Gaia DR4: first measurements, registered and post hoc", DOI 10.5281/zenodo.24808043;
  DR4XA1 "What Carries the Gaia DR4 Wide-Binary Excess? ...", DOI 10.5281/zenodo.24798824; WBD1 "Gaia DR4 Wide
  Binaries: at Matched Acceleration ...", DOI 10.5281/zenodo.24848142 (author block, licence and Gaia acknowledgement
  copied from WBD1).

## The deposit part (DRAFT, NOT PUBLISHED)

Built by `gex1_build.py`: `GEX1_zenodo_metadata.json` (title "The Question Is γ: what Gaia DR4 wide binaries can and
cannot yet say", creators, upload type and licence cc-by-4.0 as WBD1 sets them, version 1.0, related identifiers
DR4FIRST1, DR4XA1 and WBD1 with WBD1's relation type, a NEW standalone record); two files to deposit, the PDF and
`GEX1_archive_2026.zip` (this README, the Python files, `data/*.csv` and `data/facts.json`; fixed timestamps, sorted
names); `GEX1_archive_manifest.json` (sha256 of both and of every archived file). `GEX1_publish.py` copies the gates of
`closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_publish.py` and finds the token only where that script does, by
the same code, and only inside its publish step.

## What the owner would write to publish

1. Read the explainer and the checks (`gex1_audit.out`, `gex1_audit_twins.out`, `GEX1_publish_refusal_test.out`).
2. Create `closure_2026_12_05/OWNER_DECISION_YYYY-MM-DD_GEX1_ZENODO.md` (in that folder; dated on or after the kit's
   last commit) holding exactly this line once and nothing that negates publishing (no "do not", "not yet", "hold off",
   "wait", "withdraw"):

       DECISION: publish the explainer GEX1 on Zenodo

3. Commit that file by itself, after the kit's last commit.
4. `python3 -B closure_2026_12_05/GEX1_the_question_is_gamma_explainer/GEX1_publish.py --owner-permission-recorded <file> --check`,
   then the same with `--publish`.

**The gate cannot tell who wrote a decision file**: every commit in this repository carries the same git identity, so
an agent could write a file that passes. The owner must write the decision file himself, or approve its exact text,
before it is committed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
