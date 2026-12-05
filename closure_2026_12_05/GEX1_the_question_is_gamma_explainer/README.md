# GEX1: "The Question Is γ" (kit README; not in the deposited archive)

**PUBLISHED 2026-12-05: DOI 10.5281/zenodo.24863666** (concept DOI 10.5281/zenodo.24863665), version 1.0, a new standalone
record, on the owner's recorded decision `closure_2026_12_05/OWNER_DECISION_2026-12-05_GEX1_ZENODO.md`. Receipt:
`GEX1_record.json` (the PDF and the archive, md5 and size read back equal; the public record was read back by the
coordinating session). The kit below is as it stood at the deposit (local 758cea90eb); the sections that describe how to
publish are kept as the record of the gates. This file is the kit's own README and is not archived; the archive carries
`README_FOR_READERS.md`, which says nothing about deposit status.

**What it is.** A short explainer for a curious non-specialist (`GEX1_the_question_is_gamma_2026.pdf`, 8 pages, 5
charts): what γ is and how the registered pipeline reads it, why it is the question, what the registered Gaia DR4 reading
was (**UNDECIDED on both footings**, and the registered 250-500 pc repeat, also UNDECIDED), what the post hoc follow-up
found (information only), the two readings at equal strength, and what would decide it. No new measurement; every data
number is quoted from committed files (`data/facts.json`); the simulation is a TOY. Date 2026-12-05; cc-by-4.0; author
block, licence and Gaia acknowledgement as WBD1 prints them.

**History.** First built at ee2407f192. An independent review (`REVIEW_INDEPENDENT.md`, 73cdf43413) led to departure D1
(`DEPARTURES.md`) and the revision answered in `REVIEW_RESPONSE.md`.

## Files and how to run

| command (from this folder) | what it does |
|---|---|
| `nice -n 17 python3 -B gex1_sources.py` | needs the repository: reads every quoted number at a pinned commit; writes `data/facts.json` and the chart tables |
| `nice -n 17 python3 -B gamma_toy.py` | the TOY; known answers in `toy_known_answers.out` |
| `nice -n 17 python3 -B gamma_from_pairs.py --check` | the simple estimator's known answers on the toy's tables; `gamma_from_pairs_check.out` |
| `nice -n 17 python3 -B gex1_charts.py` | `charts/chart1..chart5` (PDF without creation date, PNG) from `data/*.csv` only |
| `nice -n 17 python3 -B gex1_build.py` | the PDF (tectonic, cached resources, network denied, fixed SOURCE_DATE_EPOCH), `GEX1_zenodo_metadata.json`, `GEX1_archive_2026.zip`, `GEX1_archive_manifest.json`; `GEX1_build.out` ends `BUILD: FINAL` |
| `nice -n 17 python3 -B gex1_audit.py` / `--twin` | `gex1_audit.out` / `gex1_audit_twins.out` |
| `nice -n 17 python3 -I -B GEX1_publish_refusal_test.py` (from the repository root) | `GEX1_publish_refusal_test.out` |

Chart files are numbered as in the explainer; the brief's ids: chart1 = C1, chart2 = C3, chart3 = C5 (the added chart),
chart4 = C2, chart5 = C4.

The archive holds `README_FOR_READERS.md`, `gamma_toy.py`, `gamma_from_pairs.py`, `gex1_charts.py`, `gex1_sources.py`,
`gex1_build.py`, `gex1_audit.py`, `data/*.csv` and `data/facts.json`. The deposit tooling (`GEX1_publish.py`,
`GEX1_publish_refusal_test.py`) and this README stay out of it.

## The deposit part (DRAFT, NOT PUBLISHED)

`GEX1_zenodo_metadata.json`: title "The Question Is γ: what Gaia DR4 wide binaries can and cannot yet say", creators,
upload type and licence cc-by-4.0 as WBD1 sets them, version 1.0, related identifiers DR4FIRST1 (10.5281/zenodo.24808043),
DR4XA1 (10.5281/zenodo.24798824) and WBD1 (10.5281/zenodo.24848142) with WBD1's relation type, a NEW standalone record.
Two files to deposit: the PDF and the archive. `GEX1_publish.py` copies the gates of
`closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_publish.py` (its negation pattern tightened, review O1) and finds
the token only where that script does, by the same code, and only inside its publish step.

## What the owner would write to publish

1. Read the explainer and the checks (`gex1_audit.out`, `gex1_audit_twins.out`, `GEX1_publish_refusal_test.out`).
2. Create `closure_2026_12_05/OWNER_DECISION_YYYY-MM-DD_GEX1_ZENODO.md` (in that folder; dated on or after the kit's
   last commit) holding exactly this line once, starting at the beginning of a line, and nothing that negates publishing
   (no "do not", "not yet", "hold off", "wait", "withdraw", "cancel", "revoke", "rescind"). The line must start at the
   left margin, with no spaces before it (the gate refuses an indented line):

```
DECISION: publish the explainer GEX1 on Zenodo
```

3. Commit that file by itself, after the kit's last commit.
4. `python3 -B closure_2026_12_05/GEX1_the_question_is_gamma_explainer/GEX1_publish.py --owner-permission-recorded <file> --check`,
   then the same with `--publish`.

**The gate cannot tell who wrote a decision file**: every commit in this repository carries the same git identity, so
an agent could write a file that passes. The owner must write the decision file himself, or approve its exact text,
before it is committed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
