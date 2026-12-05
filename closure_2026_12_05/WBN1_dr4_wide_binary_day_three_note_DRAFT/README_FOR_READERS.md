# "Gaia DR4 wide binaries, three days after release": the scripts, data and pre-registration behind the note

This archive goes with the results note "Gaia DR4 wide binaries, three days after release: an injection audit, a companion
fit without pair velocities, companion fingerprints, what a missing RUWE means, and a pre-registered epoch-RV veto"
(2026-12-05, cc-by-4.0). The note makes no new
registered measurement: every number in it is quoted from the project's committed files at one pinned commit
(`d3d6d257aa`). The registered Gaia DR4 wide-binary label is **UNDECIDED on both footings** (canonical and alt, never
pooled), and nothing in the note changes it. Every post hoc number is information only.

## What is here

| path | what it is |
|---|---|
| `prereg/` | the six pre-registration files of DR4RVV1, **verbatim and unedited**: `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `RESULT.md`, `rvv1_score.py`, `rvv1_lib.py`, `rvv1_forecast.out`. Their git blob hashes and the commit that last touched each, at the pinned commit, are in `data/prereg_manifest.json`; `git hash-object <file>` reproduces each blob hash. These files cite the frozen criteria and the scorer by the hashes the commits had before they were replayed onto the public branch (`ac219a7d95`, `06e56132ce`); the public commits are `e878d18e8e` and `41e5f89d49`, with the same file contents. The scorer's guard (`CRITERIA_COMMIT` in `rvv1_lib.py`) names the local commit `ac219a7d95`, which is not in the public history: an outside reader running the scorer must point the guard at the public hash `e878d18e8e`; the blob hashes in the manifest show the files are the same. `rvv1_score.py` and `rvv1_lib.py` import other files of the project and are given to be read, not run from this archive. The statistic's lookup tables (`rvv1_range_table.json`, `rvv1_drop_table.json`) are not archived; `rvv1_lib.py` regenerates them from its fixed seeds. RESULT.md and rvv1_forecast.out are the lane's outputs, archived beside the frozen criteria. |
| `data/facts.json` | every quoted number: its exact source text, `path:line`, the pinned commit, and the forms the note may print |
| `data/c*.csv` | the tables the four charts are drawn from (each row carries its source `path:line`) |
| `charts/` | the four charts, PDF and PNG |
| `WBN1_facts_macros.tex` | the TeX macros through which every number enters the note, each with its fact key and source |
| `wbn1_charts.py` | redraws the charts from `data/*.csv` alone (Python 3, matplotlib) |
| `wbn1_sources.py` | **needs a copy of the project's repository**: reads every number at the pinned commit and writes `data/` and `prereg/` |
| `wbn1_build.py` | **needs the repository's outputs and a TeX set-up (tectonic with its cache)**: builds the PDF and this archive |
| `wbn1_audit.py` | **needs the repository and the built PDF**: checks every quoted number against its source, the wording, and this archive |

## The charts

| chart | file | from |
|---|---|---|
| Chart 1, gamma-hat over injected skies per population, against the registered reading (DR4TIA1) | `charts/chart1_injection` | `data/c1_injection.csv` |
| Chart 2, companion-fingerprint splits: data against the two predictions (DR4TS1) | `charts/chart2_fingerprints` | `data/c2_fingerprints.csv` |
| Chart 3, the blend response of RUWE, missing RUWE and ipd by angle to the nearest neighbour, in the project's extract (DR4RW1) | `charts/chart3_blend` | `data/c3_blend.csv` |
| Chart 4, the pre-registered veto's forecast gamma-hat on RV-quiet pairs per hypothesis (DR4RVV1, mock skies only) | `charts/chart4_rv_forecast` | `data/c4_forecast.csv`, `data/c4_separation.csv` |

## What to keep in mind

- Sections 2 to 7 of the note are post hoc: designed after the registered DR4 reading was seen. Their numbers are
  information only and change no registered label.
- The companion populations and the detector model of the injection audit are provisional; only the companion fraction
  was taken from DR4. A later lane (DR4TIA2, section 3 of the note) built a more flexible version of that model: it keeps the
  same orbit-to-RUWE response and the rule that a star is listed as a binary only when its RUWE excess crosses a threshold,
  and adds DR4RW1's measured core and blend, missing RUWE as DR4's data model prescribes, and three free detector terms
  (gain, listing threshold, ipd efficiency). Even so it did not reproduce DR4's own pair-velocity-free observables (9 of 26
  held-out shares and flow numbers beyond 3 sigma, on a fit of 22 shares with chi-square 138 for 15 degrees of freedom;
  word NO WORD, THE DETECTOR MODEL DOES NOT FIT): DR4 lists binaries that keep single-star astrometry, and far more bright
  ones than the model makes. The lane's own files print 25 shares, 18 degrees of freedom and 29 checked quantities; an
  erratum beside the lane gives the counts used here, which the note recomputes from the lane's check output. The audit's
  shortfall rests on the shared response and listing rule; its known answers carry no companions and do not depend on them.
  DR4TIA2's fitted parameters are a misfitting model's preferences, not a measured population, and no gamma-hat was formed
  from them. The velocity-relevant companions (about 90 to 2,700 yr) lie in cells where every counted observable sees fewer
  than 20 % of companions.
- The RUWE lane's numbers are measurements on the project's two volume extracts of DR4 (inner: parallax above 3.5 mas,
  parallax_over_error above 5, parallax error below 2 mas, |b| above 10 deg; shell: parallax above 1.75 mas, the same
  other conditions; a "neighbour" is another star of the extract), not statements about all of DR4. A missing RUWE in the
  main source table marks non-AGIS astrometry (a non-single-star, crowded-field, environment or two-parameter solution),
  as DR4's data model prescribes; it is not a random dropout. The AGIS RUWE of such a star is kept in
  `all_source_astrometry`, and `ipd_frac_multi_peak` is zero for it by rule, so an ipd cut cannot act on it. The lane's
  own word for its model of the core and the blend is NOT REPRODUCED; its model is not a drop-in calibration.
- The epoch-RV veto's forecast is on mock skies only, with a PROVISIONAL scanning model whose central transit count is an
  UNVERIFIED figure relayed from outside the project. It separates the registered-size boost from DR4-rate companions by
  about 2 to 3 sigma and has no power against the high companion corner (S 0.32 / 0.49). The owner's approval to fetch the
  epoch RVs preceded the frozen criteria by five minutes; no epoch RV had been fetched or read when the criteria, the
  departures and the scorer were committed.

Related records: "The Question Is γ: what Gaia DR4 wide binaries can and cannot yet say" (DOI 10.5281/zenodo.24863666);
"Gaia DR4: first measurements, registered and post hoc" (DOI 10.5281/zenodo.24808043); "What Carries the Gaia DR4
Wide-Binary Excess? ..." (DOI 10.5281/zenodo.24798824); "Gaia DR4 Wide Binaries: at Matched Acceleration ..." (DOI
10.5281/zenodo.24848142). Registered DR4 results: DOI 10.5281/zenodo.24763220 (version 2.0; concept DOI
10.5281/zenodo.24760340).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
