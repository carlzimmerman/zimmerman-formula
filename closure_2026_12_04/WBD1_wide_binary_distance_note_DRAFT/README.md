# WBD1 deposit kit: the Gaia DR4 wide-binary excess against distance (DRAFT, NOT PUBLISHED)

**DRAFT, NOT PUBLISHED.** Nothing is deposited. Zenodo has never been contacted from this kit, and no token has been read.
Drafted 2026-12-04 at the coordinating session's request; revised the same day after an independent review
(`REVIEW_INDEPENDENT.md`, 29 findings; response in `REVIEW_RESPONSE.md`; departure D2), a second reference check
(`closure_2026_12_04/WBD1C_reference_check/REFCHECK.md`) and a new analysis written because of the review
(`closure_2026_12_04/DR4TD2_matched_distance_profile/`). That request is not permission to publish. Publishing is the
owner's act and needs his separate word, recorded as below.

**The note.** `WBD1_wide_binary_distance_2026.pdf` (6 pages): "Gaia DR4 Wide Binaries: at Matched Acceleration the Velocity
Excess over Newtonian Mock Skies is Larger at 250-500 pc than within 250 pc, and Rises over 100-500 pc on a Common Star Mix"
(subtitle: post hoc measurements, a provisional hidden-companion model, and a zero-distance limit that is not decided). It
re-states four analyses in `closure_2026_12_04/` and makes no new measurement; every number is read by `WBD1_sources.py`
at the public commit 12098d9b15 (origin/main), each blob equal to the disk bytes and every source that existed at the
first pin f0d7a2c8d1 unchanged. Frozen words, as printed on page one:
- DR4FA1: per sample NO WORD (U "NO WORD (G0 failed)"; V "NO WORD (twin failed: T_N)" canonical, "NO WORD (twin failed:
  T_N, T_S)" alt); U against V: U AND V DIFFER.
- DR4FA2: REPRODUCED; THE DIFFERENCE SURVIVES EVERY CHECK; SMOOTH TREND.
- DR4TD2 (as its json / out print them): Q1 RISES (its RESULT.md writes "THE MATCHED PROFILE RISES"); Q2 TP6 NOT
  SEPARABLE (no power) on both footings; BL "NO WORD (a gating twin failed)" canonical, DEPENDS ON THE COMPANION
  POPULATION alt; Q3 NOT DECIDABLE; Q4 SAME AT EVERY ACCELERATION; Q5 close pool NOT DECIDABLE.
- DR4TD1: Q1 "NO WORD (a gating twin or the second path failed)"; own-mix limit TP6 NOT SEPARABLE (no power), BL BELOW IT.
POST HOC, not blind; information only; no registered label changes. A NEW standalone record if published, related to
DR4FIRST1 (10.5281/zenodo.24808043) and DR4XA1 (10.5281/zenodo.24798824).

## What the owner would write to publish

1. Read the note and the checks below.
2. Create `closure_2026_12_04/OWNER_DECISION_YYYY-MM-DD_WBD1_ZENODO.md` (in that folder; dated on or after the kit's last
   commit) holding exactly this line and nothing that negates publishing (no "do not", "not yet", "hold off", "wait",
   "withdraw"):

       DECISION: publish the wide-binary distance note WBD1 on Zenodo

3. Commit that file by itself, after the kit's last commit.
4. `python3 -B closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_publish.py --owner-permission-recorded <file> --check`,
   then the same with `--publish`.

**The gate cannot tell who wrote a decision file**: every commit in this repository carries the same git identity, so an
agent could write a file that passes. The owner must write the decision file himself, or approve its exact text, before
it is committed.

## What a person must check before any publication

1. **References.** Two PROVISIONAL web look-ups through summarisers (PRIOR_ART.md and REFCHECK.md). The note prints
   titles and fields as REFCHECK.md records them; a dagger marks a field seen on one page only. Labels: read on two pages
   (1, 3, 9); two pages with the arXiv id on arXiv only (2, 6, 7); arXiv pages only (4, 10); article number not on a
   second page (8); journal fields on one page (11); the DIFFERS (5: author order, the publisher's printed; the line keeps
   REFCHECK.md's own note "[author order DIFFERS on arXiv; see list]", which refers to REFCHECK.md's list); ESA and
   arXiv pages (12, 13); one page (14-16); one page in the first look-up with no title recorded (17-20).
2. **The Gaia acknowledgement** is printed as REFCHECK.md quotes it from the DR4 credit and citation page; copy it again
   from the official page. **No DR4 data DOI** was found (the ESA DOI page returned 503); add it if the page gives one.
   The DR4 release paper has no journal volume yet.
3. **The companion model is PROVISIONAL** (DR4TR1's population from memory; DR4CS1's H4 detector with one resolution
   value). Every statement in sections 3 and 4 about companions depends on it.
4. **The repository's address is not printed**, because it contains an account name. The archive holds the analyses'
   files and code; the deeper sky machinery is cited by path and public commit. Naming the repository (in the note and in
   `related_identifiers` as isSupplementedBy) is the owner's choice.
5. **Author block and licence** are copied from KIL1's metadata and note (cc-by-4.0); confirm.

## Left out because it is not in the analyses' or look-ups' files

- Lindegren et al. 2021 (parallax zero point) and Hwang et al. 2022 (wide-binary eccentricities): not in any look-up file.
- That DR4TR1's log P 5.03 +- 2.28 is Raghavan et al.'s period distribution (the review's suggestion; no file records it).
- A companion-model run with other angular-resolution values (0.6 / 1.8 arcsec; review finding 16): a new measurement.
- The review's noise recomputations (parallax S/N per slice, proper-motion noise; O1) and the mass-scale sign (O4).
- A figure (the analyses store numbers, not plots).

## Where DR4TD2's files read differently from DR4FA2's or DR4TD1's

1. Own-mix nine-slice levels: DR4TD2 `td2_results.out` +0.012 +0.051 +0.056 +0.072 +0.099 +0.120 +0.085 +0.113 +0.120;
   DR4FA2 `levels9` +0.015 +0.047 +0.052 +0.072 +0.092 +0.121 +0.087 +0.116 +0.123 (largest difference 0.007, at 250-300 pc).
2. Own-mix slope: DR4TD2 +0.0221 +- 0.0045 per 100 pc; DR4TD1 +0.0238 +- 0.0045. Own-mix L1 limit: DR4TD2 +0.0219 +- 0.0143;
   DR4TD1 +0.0163 +- 0.0143. DR4TD2 RESULT.md says its recomputation gives +0.022 against DR4TD1's +0.024 and uses its own
   bootstrap keys (prefixed "TD2"), which set the weights; the cause is not stated beyond that.
3. D_UV is identical (DR4TD2's check K4); its per-bin D_UV equals the review's recomputation from DR4FA2's cells.
4. Q1 word: `td2_results.json` / `.out` "RISES"; RESULT.md "THE MATCHED PROFILE RISES". The note prints "RISES".

## Earlier differences between the first three analyses' files (unchanged; see the first version)

DR4FA1 V rows AmA / G_m (RESULT.md +0.045 / +0.048; json 0.0445 / 0.0475, printed with four decimals); DR4FA1 and DR4TD1
word forms (json / out forms printed); DR4TD1 separations (power table 2.20 / 2.66 and the data's own sigma 2.12 / 2.56);
DR4TD1 RESULT.md's "close pairs stay near +0.03 to +0.06" against its own +0.001 at 0-100 pc; DR4TD1 wide D sigma 0.024 /
0.029; DR4TD1 and DR4FA2 wide levels agree to 3e-17.

## Checks run

- `WBD1_build.out`: BUILD: FINAL (PDF 6 pages; Lean certificate compiles; the mutant fails on every theorem).
- `WBD1_audit.out`: 18 checks (FROZEN_CRITERIA.md section 4 plus D2's A16-A18); `WBD1_audit_MUTATE.out`: 15 twins.
- `WBD1_publish_refusal_test.out`: refusal paths only, run after the audit output was committed.
- Not covered by Lean: the reference numbering and labels (A14), the prior-art statements (A14), the Q3 word counts.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md` (append-only, D1-D2), `REVIEW_INDEPENDENT.md`, `REVIEW_RESPONSE.md`,
`WBD1_sources.py`, `WBD1_note_body.tex`, `WBD1_build.py` (-> facts, TeX / PDF, Lean and mutant, compile outputs,
metadata, archive, manifest, `WBD1_commit_map.json`), `WBD1_audit.py`, `WBD1_publish.py`, `WBD1_publish_refusal_test.py`.
Run each as `caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/<script>` from
the repository root.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
