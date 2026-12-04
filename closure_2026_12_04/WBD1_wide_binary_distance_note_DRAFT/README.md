# WBD1 deposit kit: the Gaia DR4 wide-binary excess against distance (DRAFT, NOT PUBLISHED)

**DRAFT, NOT PUBLISHED.** Nothing is deposited. Zenodo has never been contacted from this kit, and no token has been read.
Drafted 2026-12-04 at the coordinating session's request. That request is not permission to publish. Publishing is the
owner's act and needs his separate word, recorded as below. No independent review of this kit has been made yet.

**The note.** `WBD1_wide_binary_distance_2026.pdf` (5 pages): "Gaia DR4 Wide Binaries: the Velocity Excess over Newtonian
Mock Skies Rises with Distance from the Sun at Fixed Acceleration" (subtitle: a post hoc distance profile, a provisional
hidden-companion model, and a calibrated zero-distance limit). It re-states three analyses in `closure_2026_12_04/` and makes
no new measurement; every number is read by `WBD1_sources.py` from the analyses' files at the public commit f0d7a2c8d1
(origin/main), each blob checked equal to the disk bytes. Frozen words, as printed on page one:
- DR4FA1: per sample NO WORD (U: "NO WORD (G0 failed)" both footings; V: "NO WORD (twin failed: T_N)" canonical, "NO WORD
  (twin failed: T_N, T_S)" alt); U against V: U AND V DIFFER (both footings).
- DR4FA2: REPRODUCED; THE DIFFERENCE SURVIVES EVERY CHECK; SMOOTH TREND (footing-free; the same on both footings).
- DR4TD1: Q1 "NO WORD (a gating twin or the second path failed)" (the second path missed its tolerance; the rule-alone
  reading THE COMPANION MODEL PREDICTS PART OF IT (f = 44 +- 8 %) is printed as information); Q3 wide L1: TP6 NOT
  SEPARABLE (no power) / NOT SEPARABLE (no power), BL BELOW IT / BELOW IT (canonical / alt).
POST HOC, not blind; information only; no registered label changes. A NEW standalone record if published, related in its
metadata to DR4FIRST1 (10.5281/zenodo.24808043) and DR4XA1 (10.5281/zenodo.24798824).

## What the owner would write to publish

1. Read the note and the checks below.
2. Create `closure_2026_12_04/OWNER_DECISION_YYYY-MM-DD_WBD1_ZENODO.md` (dated on or after the kit's last commit) holding
   exactly this line, and nothing that negates publishing (no "do not", "not yet", "hold off", "wait", "withdraw"):

       DECISION: publish the wide-binary distance note WBD1 on Zenodo

3. Commit that file by itself, after the kit's last commit (`git add -- <file> && git commit -m "..." -- <file>`).
4. `python3 -B closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_publish.py --owner-permission-recorded <file> --check`
   (gates only; no network, no token), then the same with `--publish`.
The script refuses before any token read or network call unless every gate passes (FROZEN_CRITERIA.md section 7;
`WBD1_publish_refusal_test.out` shows 0 network calls and 0 token or helper opens over 10 end-to-end cases, 11 decision
fixtures, 3 resume fixtures and a post-decision gate run).

## What a person must check before any publication

1. **References.** The list rests on ONE PROVISIONAL web look-up through a summariser
   (`closure_2026_12_04/DR4WBP1_wide_binary_distance_prior_art/PRIOR_ART.md`); no second reference check has been made for
   this kit. Titles were not recorded by the look-up, so the note prints authors, year, journal, DOI and arXiv id only. Two
   entries are PARTLY READ (Shepherd et al. 2026; the El-Badry 2024 review) and are labelled "partly read: fields seen
   only"; four are read on the page with their full text partly read (Chae et al. 2026, Banik et al. 2024, Cookson et al.
   2026, Pittordis et al. 2025). The statements from partly read full texts (Cookson et al. 2026's 150 pc test, Chae et
   al. 2026's P(vtilde > 1.4), Shepherd et al. 2026's 15-20 %) are marked in the note and must be read in the sources.
2. **The Gaia acknowledgement and the DR4 data citation are not printed**: no checked text is in the record's files. Add
   them from the official Gaia pages before publication.
3. **The companion model is PROVISIONAL** (DR4TR1's population from memory; DR4CS1's H4 detector calibrated on the 250 pc
   field and used to 500 pc). Every statement about the model in the note depends on it, including the zero-distance
   calibrations and the information-only distances in Section 4.
4. **The author block and licence** are copied from KIL1's metadata and note (cc-by-4.0); confirm.
5. **Files that quote the owner's chat words** would be cited by path and commit, not archived; none of the archived files
   does. The context files are cited, not archived (D1): DR4FIRST1_record.json @ 0f8801b0ea; DR4PZ1 FROZEN_CRITERIA.md @
   699912d229; DR4SX1 FROZEN_CRITERIA.md @ 71e5da110e; DR4XA1_note_body.tex @ 571a31f17b; DR4XA1_record.json @
   517d151fce; KIL1.zenodo.json @ 318f54f463; KIL1_note_body.tex @ 9f9c24db5a (all on origin/main). KIL1 is itself an
   unpublished draft; only its author block and licence are used.

## Left out because it is not in the analyses' files

- The Gaia acknowledgement text and the DR4 data-release citation; reference titles.
- Any figure (the analyses store numbers, not plots); a distance profile of the close pool from DR4FA2 (only DR4TD1 has it).
- A test of the slight boost TP6 with power (DR4TD1: separation 2.2 / 2.7 sigma_eff, below its 3-sigma line).
- Eccentricity, mass-scale and chance-pair effects that grow with distance (not modelled by any of the three analyses).
- The HI / LO corners' per-slice residuals are in `td1_results.json` but not printed (space); the note prints their D_UV
  fractions.
- A near-far comparison at matched apparent and absolute magnitude at once (not possible: the distance moduli are disjoint).

## Numbers or statements that read differently between the analyses' files

1. DR4FA1 V rows AmA and G_m: RESULT.md prints +0.045 and +0.048; `fa1_results.json` holds 0.044471 and 0.047500
   (`fa1_results.out` +0.0445 and +0.0475). RESULT.md rounded the 4-decimal values again. The note prints +0.0445 and
   +0.0475 (D1, item 3).
2. DR4FA1 per-sample words: RESULT.md's table reads "NO WORD (G0 failed; twins T-N, T-S failed)" (U) and "NO WORD (twin T-N
   failed)" (V canonical); `fa1_words.json` / `.out` read "NO WORD (G0 failed)" and "NO WORD (twin failed: T_N)" /
   "NO WORD (twin failed: T_N, T_S)". The note prints the json / out forms.
3. DR4TD1 Q1 word: FROZEN_CRITERIA.md section 6 "NO WORD (second path failed)"; RESULT.md "NO WORD (the second path failed,
   D-TD1-02)"; `td1_results.json` / `.out` "NO WORD (a gating twin or the second path failed)". The note prints the json /
   out form.
4. DR4TD1 TP6 and BL separations: RESULT.md's plain words and power paragraph give 2.2 / 2.7 and 7.7 / 8.2 (power table,
   median calibration sigma); its Q3 table gives 2.1 / 2.6 (and `td1_results.json` 7.36 / 7.87 for BL) with the data's own
   sigma (D-TD1-01 item 5). The note prints both, labelled.
5. DR4TD1 RESULT.md's plain words say the data's close pairs "stay near +0.03 to +0.06 at every distance"; its own Q2 table
   gives +0.001 +- 0.015 at 0-100 pc (and +0.032 / +0.034 at 400-500 pc).
6. DR4TD1 RESULT.md's Q3 table prints wide D as +0.015 +- 0.029 (sigma_eff) while its text gives +0.015 +- 0.024 (fit
   sigma). The note prints +0.015 +- 0.024 with sigma_eff 0.029 in its own column.
7. DR4TD1's data wide levels equal DR4FA2's `levels9` to 3e-17, not bit for bit (DR4TD1's own K4: max diff 2.8e-17); the
   Lean theorem `td1_wide_levels_reproduce_dr4fa2` uses a 1e-12 bound.

## Checks run

- `WBD1_build.out`: BUILD: FINAL (PDF 5 pages; Lean 28 theorems compile; the mutant fails on all 28).
- `WBD1_audit.out`: the 15 checks of FROZEN_CRITERIA.md section 4; `WBD1_audit_MUTATE.out`: 12 planted-error twins.
- `WBD1_publish_refusal_test.out`: refusal paths only.
- Lean covers: reproduction within DR4FA1's sigma; D_UV / sigma; no check in the word moves a third; every printed check
  change; the apparent-magnitude fall and kept fractions; zero crossing over Z1's shift; the SMOOTH TREND rule, every slice
  z and widened z; TP6's D_UV below 0.001; the second path's miss; f and the 3.13-sigma shortfall; F_hi within 2 sigma;
  ablation shares; companion fraction ratio; every Table 1 residual = data - model; the overall residuals; DR4TD1 = DR4FA2
  wide levels; slope fraction; TP6 not separable and BL BELOW IT per footing; the limit ordering N < data < C < TP6 + C <
  BL + C per footing; zN, zC, zT as printed; BL power and false-AT rates; sample sizes. Not covered: the counts of Q3
  words by template (string counting; build and audit A5), the reference numbering, and the prior-art statements (A14).

## Files

`FROZEN_CRITERIA.md` (committed alone first), `DEPARTURES.md` (append-only), `WBD1_sources.py`, `WBD1_note_body.tex`,
`WBD1_build.py` (-> `WBD1_facts.json`, `WBD1_wide_binary_distance_2026.tex/.pdf`, `WBD1.lean`, `WBD1_MUTATE.lean`,
`compile.txt`, `compile_MUTATE.txt`, `WBD1.zenodo.json`, `WBD1_archive_2026.zip`, `WBD1_archive_manifest.json`,
`WBD1_tex_build.txt`, `WBD1_build.out`), `WBD1_audit.py`, `WBD1_publish.py`, `WBD1_publish_refusal_test.py`.
Run each as `caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/<script>` from
the repository root (build, then audit after the kit is committed, then `--twin`, then the refusal test).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
