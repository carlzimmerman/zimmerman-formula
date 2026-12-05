# "Gaia DR4 wide binaries, day three": the scripts, data and pre-registration behind the note

This archive goes with the results note "Gaia DR4 wide binaries, day three: an injection audit, companion fingerprints,
the missing-RUWE population, and a pre-registered epoch-RV veto" (2026-12-05, cc-by-4.0). The note makes no new
registered measurement: every number in it is quoted from the project's committed files at one pinned commit
(`9813359093`). The registered Gaia DR4 wide-binary label is **UNDECIDED on both footings** (canonical and alt, never
pooled), and nothing in the note changes it. Every post hoc number is information only.

## What is here

| path | what it is |
|---|---|
| `prereg/` | the pre-registration DR4RVV1, **verbatim and unedited**: `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `RESULT.md`, `rvv1_score.py`, `rvv1_lib.py`, `rvv1_forecast.out`. Their git blob hashes and the commit that last touched each, at the pinned commit, are in `data/prereg_manifest.json`; `git hash-object <file>` reproduces each blob hash. These files cite the frozen criteria and the scorer by the hashes the commits had before they were replayed onto the public branch (`ac219a7d95`, `06e56132ce`); the public commits are `e878d18e8e` and `41e5f89d49`, with the same file contents. `rvv1_score.py` and `rvv1_lib.py` import other files of the project and are given to be read, not run from this archive. |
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
| Chart 3, the blend response of RUWE, missing RUWE and ipd by angle to the nearest neighbour (DR4RW1) | `charts/chart3_blend` | `data/c3_blend.csv` |
| Chart 4, the pre-registered veto's forecast gamma-hat on RV-quiet pairs per hypothesis (DR4RVV1, mock skies only) | `charts/chart4_rv_forecast` | `data/c4_forecast.csv`, `data/c4_separation.csv` |

## What to keep in mind

- Sections 2 to 6 of the note are post hoc: designed after the registered DR4 reading was seen. Their numbers are
  information only and change no registered label.
- The companion populations and the detector model of the injection audit are provisional; only the companion fraction
  was taken from DR4.
- The RUWE lane's own word for its model of the core and the blend is NOT REPRODUCED; its measured shares are
  measurements, its model is not a drop-in calibration. The statement that a missing-RUWE star passes an ipd cut by
  construction is about the project's extract, where the integer column has no null marker.
- The epoch-RV veto's forecast is on mock skies only, with a PROVISIONAL scanning model whose central transit count is an
  UNVERIFIED figure relayed from outside the project. At best it separates the two readings by about 2 to 3 sigma.

Related records: "The Question Is γ: what Gaia DR4 wide binaries can and cannot yet say" (DOI 10.5281/zenodo.24863666);
"Gaia DR4: first measurements, registered and post hoc" (DOI 10.5281/zenodo.24808043); "What Carries the Gaia DR4
Wide-Binary Excess? ..." (DOI 10.5281/zenodo.24798824); "Gaia DR4 Wide Binaries: at Matched Acceleration ..." (DOI
10.5281/zenodo.24848142). Registered DR4 results: DOI 10.5281/zenodo.24763220.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
