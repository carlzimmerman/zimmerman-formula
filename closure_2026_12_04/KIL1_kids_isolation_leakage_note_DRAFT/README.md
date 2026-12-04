# KIL1 deposit kit: how isolated are photometrically isolated lenses? (DRAFT, NOT PUBLISHED)

**DRAFT, NOT PUBLISHED.** Nothing is deposited. Zenodo has never been contacted from this kit, and no token has been
read. Drafted 2026-12-04 at the coordinating session's request after the DR4LIT4 literature scan; revised the same day
after an independent review (`REVIEW_INDEPENDENT.md`, 30 findings; response in `REVIEW_RESPONSE.md`; departure D7), and
again after the analyses corrected their own files, HFG1 landed and a citation look-up was made (departure D8), and
after a second, independent reference check (departure D9).
That request is not permission to publish.

**The note.** `KIL1_kids_isolation_leakage_2026.pdf` (6 pages): "How Isolated Are Photometrically Isolated Lenses? The
KiDS Galaxy-Galaxy Lensing Signal at 0.5-1.1 Mpc Under Stricter Photometric Selections and a DESI Spectroscopic Check".
It leads with the catalogue authors' own caveat, quoted from B21's arXiv version (Appendix A; the journal text was not
read): the note measures how the signal beyond that depends on the lens selection; it does not claim to discover that the
selection leaks. It re-states four analyses (KSI1, KSY1, KSI2 in `closure_2026_12_03/`; HFG1 in `closure_2026_12_04/`) and computes no new measurement, apart from one
overlap count labelled "counted for this note, not an analysis number" (D7):
- KSI1, DESI DR1 spectroscopic veto: frozen word NO VERDICT / NO VERDICT; would-be NO POWER / NO POWER; leads only.
- KSY1, stricter photometric selections and measurement checks: the frozen code reads NO VERDICT (check K2); the frozen
  random-point word is RANDOM SIGNAL MATTERS; the other words are read under its departures D1-D9 (D6 for the randoms).
- KSI2, splits by sky, brightness and redshift (POST HOC): THE GAP IS THE SAME IN BOTH HALVES (2-sigma consistency).
- HFG1, host-free lenses with the measurement's own errors and deeper host windows (POST HOC, not blind): canonical
  FAILS AROUND HOST-FREE LENSES; ISOLATION CONVERGED; alt FAILS (FRAGILE: F1 additive, own covariance reads PASSES)
  AROUND HOST-FREE LENSES; ISOLATION CONVERGED; No recommendation.
Three readings are set out with the readings for and against each; the analyses do not separate them. No registered
word and no gate count changes. A NEW standalone record if published, related to FBL1 (10.5281/zenodo.24810483).

## What a person must do before any publication (still open after D9)

1. **Read the references yourself.** The list rests on two PROVISIONAL look-ups through web summarisers
   (`closure_2026_12_04/KIL1C_citation_lookup/CITATIONS.md`, `closure_2026_12_04/REFCHK1_second_reference_check/REFCHECK.md`).
   Each entry is labelled in the note: nine read on two pages; Wright et al. 2020 read on two pages with its title
   printed in the DOI record's form (the arXiv form, "Photometric Redshift Calibration with Self Organising Maps", is
   kept in `KIL1_facts.json`); the group catalogue [10] read on one page only (no other page exists for it); the
   group-catalogue paper [11] with its DOI read on one page only. Also copy the acknowledgement texts' characters
   (dashes, apostrophes) from the official pages; the note prints them as REFCHECK.md quotes them.
2. **The journal text of B21's quotations was not readable** (A&A pages returned 403 to both look-ups). Both quoted
   sentences were read on two arXiv renderings (ar5iv and arxiv.org/html); check them against the A&A text.
3. **The unit of the group catalogue's LOGMSTAR column is unresolved.** The group-catalogue page gives a luminosity
   unit (log Lsun/h^2) with the description "Stellar mass estimated from the" FastSpecFit catalogue; FastSpecFit's
   "latest" data model gives Msun, "Logarithmic stellar mass (h=1.0, Chabrier+2003 initial mass function)". The note
   states both and resolves neither; whether the DR1 data model reads the same was not checked.

Done in this revision: the DESI and KiDS acknowledgement texts are in the note (audit A15 checks them against
REFCHECK.md); DESI's page also asks that the DR1 paper be cited (it is, [9]) and puts its data under CC BY 4.0 with
changes indicated on redistribution: the kit redistributes no DESI data (its archive holds the analyses' derived
numbers, not DESI files). The KiDS bright-sample page asks for Bilicki et al. 2021 (cited, [6]) and the KiDS DR4
acknowledgement (included). "KiDS DR4.1" is defined on the KiDS DR4 page (a re-release of April 16 2020 with updated
catalogues for 196 tiles); the note says so and cites that page.

## What the owner would need to say to publish

A separate owner decision file, committed by itself, named `OWNER_DECISION_YYYY-MM-DD_...md` with a date not before
the kit's commit, that names KIL1 and Zenodo, contains the line

    DECISION: publish KIL1 on Zenodo

and does not say "do not publish" (or any other negation of publishing) anywhere. `KIL1_publish.py` refuses without
such a file, refuses unless the build is FINAL and the audit passes, and refuses unless every deposit file is committed
as on disk. The refusal test (`KIL1_publish_refusal_test.out`) shows the refusals, including a "do not publish" file,
with no network call and no token or helper open.

**Archive default (owner's call).** Files that quote the owner's chat words (KSI1's criteria and result, KSI2's and
KSY1's criteria, KSY1's result, TAE1's result, HFG1's result, and the review) are left out of the archive and cited by repository path
and commit in `CITED_NOT_ARCHIVED.txt` inside the zip and in `KIL1_archive_manifest.json`. They are already in the
public repository; a deposit would be a further distribution. The owner can reverse this default by saying so.

## How to rebuild and check (from the repository root, in order: build && verify && publish)

    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_count_overlap.py        # the one count (seconds)
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_build.py               # ends "BUILD: FINAL"
    # commit the kit, then (A3 compares every source with HEAD):
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_audit.py               # "AUDIT: PASS (15 of 15 checks pass)"
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_audit.py --twin        # "15 of 15 twins bite"
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_publish_refusal_test.py # REFUSAL TEST: PASS

The overlap count reads `real_research/data/lensing_rar/cfg96_isoflags.npz`, which is git-ignored staged data; its
sha256 is recorded in `KIL1_count_overlap.json`. The Lean certificate (`KIL1.lean`, 58 theorems) and its mutant
(`KIL1_MUTATE.lean`, every theorem negated) are compiled by the build with `lake env lean` from
`fable_independent_2026/lean_2026`, network denied; no shared Lean project file is edited.

## What a reviewer should check

1. Every number and word in the PDF against the analyses' files (the facts file names each key and the sha256 of each
   source); frozen words before any reading, everywhere.
2. That the three readings are at equal standing, each with its readings for and against, and nothing claimed beyond
   the analyses' words, title and abstract included.
3. That HF is presented as a separate selection (overlap count, per-bin table) and the KSI1 veto by its geometry.
4. That every footing-dependent number appears for both footings.
5. The veto's volume ratios (6.6x, 2.0x at z = 0.15) are KSI1's D10, no longer the review's estimate; HFG1's data / model
   split replaces the unsourced "+0.05 dex".
6. The reference list against CITATIONS.md (audit A14 checks each printed field occurs there).

## Not in the analyses (left out of the note)

- A spectroscopic test with enough lenses to read (KSI1: 4,417 against a floor of 5,000).
- A tested difference between KSI1's matched lenses and W10, with an error.
- The eligible pool for the DESI match (KiDS-N, r < 19.5) and the fibre completeness by environment.
- An error on HFG1's data / model split of the host-free fall (the split has no error in its file).
- A weighted mean HF / W10 ratio with an error (KSY1's `r_G1M_mean` is an unweighted mean over 16 points).
- Per-bin data ratios at 1.3-2.7 Mpc, and any 1.3-2.7 Mpc reading in the ratio data form (KSY1 D2, KSI1 D9).
- A leaked-satellite fraction measured in these analyses; a model-side test for hosted lenses; a size estimate of
  satellite contamination (review 30).
- B21's own isolated lens list.
- The group finder's satellite purity on DESI DR1 (not found by either reference look-up).

## Arithmetic statements the Lean certificate does not cover

Direct quotations of analysis numbers (per-bin ratios, T0-T3 values, chi^2 and p values, set sizes as printed) are
checked by the audit against the files, not by Lean. The review's 2.0x / 6.6x volume ratios are the review's.
The per-group HFG1 values and the reference fields are quotations, checked by the audit (A12, A14), not by Lean.

## Statements in the analyses that looked inconsistent between files

Resolved by the analyses' own corrections of 2026-12-04 (0dc76c6d96 / e9fb87e02a): the 6.9 vs 6.84 sigma, the KSI1
Delta_C rounding (-0.113), the KSI2 BRIGHT rounding (-0.047), the definition of "host", the two gap_G1M values (weights
from different randoms), and the HF model's mechanism (KSY1's addendum now gives a deficit, not "more counted
neighbours"). HFG1's own rewording (origin d98202de6e) resolved two more: its RESULT.md now prints the alt word
exactly as its output files do, and says "speaks against" for the depth convergence, as the note does. Still open:
1. What the note said before against HFG1: the D7 note gave the HF model's rise as "about 0.05 dex" (KSY1 RESULT text)
   and ISO1's counts-only shift 0.043 / 0.042; HFG1 measures the model part as -0.034 / -0.034 and the data part as
   -0.145 / -0.145 (`hfg1_info_model.json`). The D7 note's "data fall about 0.13" becomes 0.145.
2. Around HF the 0.5-1.1 Mpc reading is +0.005 / +0.002 in KSY1's ratio form, +0.010 / +0.007 in its additive form,
   and +0.034 / +0.031 on HFG1's own profile and errors; all pass. Different data forms, not a conflict.
3. KSY1's addendum's f20 bins sum to 93,012, not 93,020 (8 lenses outside B21's bins), as W10's sum to 181,431 (46).
4. This kit's own: commit 4f1eda82b5's message says "292 printed needles"; its KIL1_audit.out said 309.

## Files

| file | what it is |
|---|---|
| `FROZEN_CRITERIA.md` | committed alone first (8af4e257a2) |
| `DEPARTURES.md` | D1-D9 (D7, D8 and D9 each committed alone before a rebuild) |
| `REVIEW_INDEPENDENT.md`, `REVIEW_RESPONSE.md` | the review (not edited) and the response table |
| `KIL1_count_overlap.py` -> `.json` | the one count for this note (not an analysis number) |
| `KIL1_sources.py` | reads every number and word from the files; sha256 of each |
| `KIL1_build.py` | facts, derived arithmetic, note, Lean, metadata, archive; ends BUILD: FINAL |
| `KIL1_note_body.tex` -> `KIL1_kids_isolation_leakage_2026.tex` / `.pdf` | the note |
| `KIL1_facts.json` | values, words, texts, commits, source sha256, derived values, every printed needle |
| `KIL1.lean`, `KIL1_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt` | the certificate, its mutant, both outputs |
| `KIL1_audit.py` -> `KIL1_audit.out`, `KIL1_audit_MUTATE.out` | audit A1-A15 and 15 planted-error twins |
| `KIL1_publish.py`, `KIL1_publish_refusal_test.py` -> `.out` | the publish script and its refusal test |
| `KIL1.zenodo.json` | metadata for a new standalone record (creators and licence copied from FBL1's) |
| `KIL1_archive_2026.zip`, `KIL1_archive_manifest.json` | archive with sha256; owner-quoting files cited, not archived |

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. Adopts nothing.
