# FBL1 FROZEN CRITERIA: a deposit kit (DRAFT) for the form B lensing note

Committed alone, before any generator script, fact extraction or note text. Drafted 2026-12-03 on the owner's
"draft the form B lensing note". The draft is not permission to publish: publishing needs a separate owner decision,
committed by itself, that names FBL1 and Zenodo.

kappa = 1/2 and 5.41 FITTED. Footings (canonical / alt) never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a
gravitating field component, never a particle. Adopts nothing.

## 1. Scope

A short note (about 3-5 pages) that reports, as a negative result, where form B stands against galaxy-galaxy lensing
beyond 0.5 Mpc (gate G11a: KiDS ESD of B21's isolated lenses) and the outer cluster shear (gate G13a / scorecard row 20),
at the adopted stiffness P9 (OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md) with rule 6. The cited lanes, all under
`closure_2026_12_03/`, with RESULT.md committed and equal on origin/main:

- FBR1_form_b_rows_at_p9: G11a and G13a at P9 with rule 6; Amendment A2's audit (neighbours inside r_ta counted once).
- ISO1_g11a_isolation_selection: G11a with the neighbour inputs conditioned on B21's isolation selection; Amendment A1
  (redshift window).
- OSK1_outskirts_one_parameter: one multiplier on the cold dark energy outside the third caustic (POST HOC).
- CRL1_correlated_component_g11a: form B's own correlated (two-halo) matter added to G11a (not blind).
- RTG13_red_team_cluster_shear: the outer-cluster-shear measurement assumptions moved by their stated uncertainties.
- Context only, no number graded here: STF1, STF2 and the P9 decision file.

Out of scope: every other gate row, the wide binaries, kappa, the G8c / G2 / G15 owner items, the row 12 / 13 erratum
material in FBR1 (named in one sentence as owner material at most).

## 2. What is quoted

- Every number in the note is read by `FBL1_sources.py` from the cited lanes' committed RESULT.md (table rows and
  sentences, by regex) or their committed outputs; none is typed into the note. The build fills the note's placeholders
  from `FBL1_facts.json`.
- Each lane's word is quoted as the lane wrote it (FAILS / FAILS, ONE NUMBER CANNOT FIT KIDS, G11a FAILS EVEN AT THE
  UPPER BOUND, NOT REPAIRED, MASS BUDGET EXCEEDED, T1 NOT COMPUTED).
- The 0.5-1.1 Mpc shortfall is reported as the chain the record holds, in order: FBR1 at P9 before the audit, FBR1 after
  the A2 audit, ISO1 (the current G11a harness). The note says which figure is current and that earlier figures are
  superseded.
- What the data want (excess mass at 0.5-3 Mpc concentrated toward the lens) is attributed to CRL1 and OSK1 as their
  reading, not as a result of this note.
- Each lane's status is stated: criteria commit, blind or not, POST HOC where the lane says so.

## 3. Forbidden wording

The note, metadata and README must not say or imply: that the data favour, support, confirm or rule out LCDM or the
framework as a whole; "cold dark matter" or "CDM-like" for form B's cold component; that a number here is a prediction
made before the data; that any registered word changes; that this note adopts, retires or recommends anything. No home
path, e-mail address or personal name other than the metadata creator.

## 4. Checks (build and audit)

- Build: facts written; note compiled with tectonic offline (network denied); a Lean 4 certificate on the comparisons
  the note states (sigma ratios against the 2-sigma group line, Z against ZN4's line 2, orderings, signs), with a mutant
  in which every theorem is negated and must fail on every theorem; an archive of every file read plus each cited lane's
  FROZEN_CRITERIA / RESULT / DEPARTURES / AMENDMENT files, only files tracked at HEAD, with a sha256 manifest. Ends
  "BUILD: FINAL" only if all of that holds.
- Audit (`FBL1_audit.py`): A1 build FINAL; A2 facts re-read in a fresh process equal the facts file; A3 every archived
  lane file committed at HEAD and unchanged; A4 every Lean literal equals its fact; A5 certificate compiles, mutant fails
  on every theorem; A6 page one carries the banner, both G11a / G13a words and the current 0.5-1.1 Mpc figure; A7 no
  forbidden string (section 3) in note, PDF text, metadata, archive; A8 archive = manifest; A9 metadata is a new
  standalone record with its related DOIs and banner.
- `--twin`: planted errors, each must fail at least one check (a fact moved, banner dropped, forbidden word inserted,
  related DOI dropped, source edited after commit, Lean literal moved, "cold dark matter" in the metadata).
- Publish refusal test: the publish script refuses without a committed decision file naming FBL1 and Zenodo, before any
  network call or token read.
- An independent review of the PDF against the lane RESULT.md files, by a reader not given this kit's conclusions;
  every fix is recorded in DEPARTURES.md.
