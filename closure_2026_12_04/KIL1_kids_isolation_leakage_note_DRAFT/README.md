# KIL1 deposit kit: how isolated are photometrically isolated lenses? (DRAFT, NOT PUBLISHED)

**DRAFT, NOT PUBLISHED.** Nothing is deposited. Zenodo has never been contacted from this kit, and no token has been
read. Drafted 2026-12-04 at the coordinating session's request after the DR4LIT4 literature scan; revised the same day
after an independent review (`REVIEW_INDEPENDENT.md`, 30 findings; response in `REVIEW_RESPONSE.md`; departure D7).
That request is not permission to publish.

**The note.** `KIL1_kids_isolation_leakage_2026.pdf` (5 pages): "How Isolated Are Photometrically Isolated Lenses? The
KiDS Galaxy-Galaxy Lensing Signal at 0.5-1.1 Mpc Under Stricter Photometric Selections and a DESI Spectroscopic Check".
It leads with the catalogue authors' own caveat (B21 trust their isolation to about 0.3 Mpc, as the record transcribes
it): the note measures how the signal beyond that depends on the lens selection; it does not claim to discover that the
selection leaks. It re-states three analyses (all `closure_2026_12_03/`) and computes no new measurement, apart from one
overlap count labelled "counted for this note, not an analysis number" (D7):
- KSI1, DESI DR1 spectroscopic veto: frozen word NO VERDICT / NO VERDICT; would-be NO POWER / NO POWER; leads only.
- KSY1, stricter photometric selections and measurement checks: the frozen code reads NO VERDICT (check K2); the frozen
  random-point word is RANDOM SIGNAL MATTERS; the other words are read under its departures D1-D9 (D6 for the randoms).
- KSI2, splits by sky, brightness and redshift (POST HOC): THE GAP IS THE SAME IN BOTH HALVES (2-sigma consistency).
Three readings are set out with the readings for and against each; the analyses do not separate them. No registered
word and no gate count changes. A NEW standalone record if published, related to FBL1 (10.5281/zenodo.24810483).

## What the owner would need to say to publish

A separate owner decision file, committed by itself, named `OWNER_DECISION_YYYY-MM-DD_...md` with a date not before
the kit's commit, that names KIL1 and Zenodo, contains the line

    DECISION: publish KIL1 on Zenodo

and does not say "do not publish" (or any other negation of publishing) anywhere. `KIL1_publish.py` refuses without
such a file, refuses unless the build is FINAL and the audit passes, and refuses unless every deposit file is committed
as on disk. The refusal test (`KIL1_publish_refusal_test.out`) shows the refusals, including a "do not publish" file,
with no network call and no token or helper open.

**Archive default (owner's call).** Files that quote the owner's chat words (KSI1's criteria and result, KSI2's and
KSY1's criteria, KSY1's result, TAE1's result, and the review) are left out of the archive and cited by repository path
and commit in `CITED_NOT_ARCHIVED.txt` inside the zip and in `KIL1_archive_manifest.json`. They are already in the
public repository; a deposit would be a further distribution. The owner can reverse this default by saying so.

## How to rebuild and check (from the repository root, in order: build && verify && publish)

    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_count_overlap.py        # the one count (seconds)
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_build.py               # ends "BUILD: FINAL"
    # commit the kit, then (A3 compares every source with HEAD):
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_audit.py               # "AUDIT: PASS (13 of 13 checks pass)"
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_audit.py --twin        # "10 of 10 twins bite"
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_publish_refusal_test.py # REFUSAL TEST: PASS

The overlap count reads `real_research/data/lensing_rar/cfg96_isoflags.npz`, which is git-ignored staged data; its
sha256 is recorded in `KIL1_count_overlap.json`. The Lean certificate (`KIL1.lean`, 49 theorems) and its mutant
(`KIL1_MUTATE.lean`, every theorem negated) are compiled by the build with `lake env lean` from
`fable_independent_2026/lean_2026`, network denied; no shared Lean project file is edited.

## What a reviewer should check

1. Every number and word in the PDF against the analyses' files (the facts file names each key and the sha256 of each
   source); frozen words before any reading, everywhere.
2. That the three readings are at equal standing, each with its readings for and against, and nothing claimed beyond
   the analyses' words, title and abstract included.
3. That HF is presented as a separate selection (overlap count, per-bin table) and the KSI1 veto by its geometry.
4. That every footing-dependent number appears for both footings.
5. The review's volume estimate is quoted as the review's, with its assumptions; it is not an analysis number and not
   certified in Lean.

## Not in the analyses (left out of the note)

- A spectroscopic test with enough lenses to read (KSI1: 4,417 against a floor of 5,000).
- A tested difference between KSI1's matched lenses and W10, with an error.
- The eligible pool for the DESI match (KiDS-N, r < 19.5) and the fibre completeness by environment.
- A file value and an error for the HF model's own rise at 0.5-1.1 Mpc (KSY1 RESULT.md gives +0.05 dex as text only;
  ISO1's counts-only shift is the nearest file value).
- A weighted mean HF / W10 ratio with an error (KSY1's `r_G1M_mean` is an unweighted mean over 16 points).
- Per-bin data ratios at 1.3-2.7 Mpc, and any 1.3-2.7 Mpc reading in the ratio data form (KSY1 D2, KSI1 D9).
- A leaked-satellite fraction measured in these analyses; a model-side test for hosted lenses; a size estimate of
  satellite contamination (review 30).
- B21's own isolated lens list.

## Arithmetic statements the Lean certificate does not cover

Direct quotations of analysis numbers (per-bin ratios, T0-T3 values, chi^2 and p values, set sizes as printed) are
checked by the audit against the files, not by Lean. The review's 2.0x / 6.6x volume ratios are the review's.
"About 0.05 dex is the model's own rise" is KSY1's text, quoted.

## Statements in the analyses that looked inconsistent between files

1. KSY1 RESULT.md: HF drop "-0.179 +- 0.026 (6.9 s)"; from `ksy1.json` it is 6.84 sigma (alt 6.83). The note prints 6.8.
2. KSI1 RESULT.md: "Delta_C ... -0.112 +- 0.054 on both footings"; `ksi1.json` canonical -0.11251 (-0.113), alt -0.11236.
3. KSY1 RESULT.md: "no photometric host within 230 Mpc"; the definition (LTP1 PREDICTION.md, ISO1 RESULT.md) is no
   galaxy at least 0.3 dex more massive within R_h in projection and |Delta chi| < 230 Mpc.
4. KSY1 T2 "gap_G1M": `ksy1.json` 1.2045 / 1.1947; `ksy1_t2_d6.json` 1.1928 / 1.1816 (about 1 % apart, unexplained).
5. KSI1 RESULT.md writes W10 as "+0.185 (7.5 s)" and "+0.185 +- 0.020": bracket (A-1)/sigma_A, +- on log A (a hazard).
6. KSI2 RESULT.md prints the BRIGHT Delta as -0.048; `ksi2.json` gives -0.04748 (-0.047).
7. The HF model's mechanism: KSY1 RESULT.md says the model rises "from more counted neighbours"; ISO1 RESULT.md
   records a neighbour deficit around host-free lenses (-2.14e11 Msun per lens) that "had been raising the model".
8. `ksy1_perbin.out`'s W10 bin counts sum to 181,431, not 181,477: 46 W10 lenses (and 5 HF lenses) lie outside B21's four
   mass bins. Not an error; the note says so.
9. This kit's own: commit 4f1eda82b5's message says "292 printed needles"; the `KIL1_audit.out` it committed said 309
   (the message was written from an earlier run). History is not rewritten.

## Files

| file | what it is |
|---|---|
| `FROZEN_CRITERIA.md` | committed alone first (8af4e257a2) |
| `DEPARTURES.md` | D1-D7 (D7, the revision after review, committed alone before the rebuild) |
| `REVIEW_INDEPENDENT.md`, `REVIEW_RESPONSE.md` | the review (not edited) and the response table |
| `KIL1_count_overlap.py` -> `.json` | the one count for this note (not an analysis number) |
| `KIL1_sources.py` | reads every number and word from the files; sha256 of each |
| `KIL1_build.py` | facts, derived arithmetic, note, Lean, metadata, archive; ends BUILD: FINAL |
| `KIL1_note_body.tex` -> `KIL1_kids_isolation_leakage_2026.tex` / `.pdf` | the note |
| `KIL1_facts.json` | values, words, texts, commits, source sha256, derived values, every printed needle |
| `KIL1.lean`, `KIL1_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt` | the certificate, its mutant, both outputs |
| `KIL1_audit.py` -> `KIL1_audit.out`, `KIL1_audit_MUTATE.out` | audit A1-A13 and ten planted-error twins |
| `KIL1_publish.py`, `KIL1_publish_refusal_test.py` -> `.out` | the publish script and its refusal test |
| `KIL1.zenodo.json` | metadata for a new standalone record (creators and licence copied from FBL1's) |
| `KIL1_archive_2026.zip`, `KIL1_archive_manifest.json` | archive with sha256; owner-quoting files cited, not archived |

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. Adopts nothing.
