# GLN1 frozen criteria: a short standalone note on the Gaia DR4 quasar glide against the circular-orbit acceleration at the Sun (DRAFT, NOT PUBLISHED)

**DRAFT, NOT PUBLISHED.** Status: FROZEN when this file is committed alone, before any kit code, facts file or note text
exists. Nothing is deposited; Zenodo is never contacted; no token is read; no network. Publishing is the owner's act and
needs his separate word, recorded as in section 7. This kit makes no new measurement and reads no new data: every number
is read from the lanes' committed files at the pin; the note's own arithmetic is limited to differences, ratios,
percentages, unit conversions with a constant printed in a source file, quadrature sums of quoted errors and sigma
distances, and that arithmetic is certified (section 5). A number not in the files is left out and listed in the README.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## 0. What was known before this file

Read in full: QAC1 (`RESULT.md`, `FROZEN_CRITERIA.md`, `AMENDMENT_A1_FORECAST_SEPARATION.md`, `DEPARTURES.md`,
`RED_TEAM.md`, `qac1_dr4.out` / `.json`, `qac1_redteam_vc.out`), QAC2 (`RESULT.md`, `DEPARTURES.md`, `qac2_run.out` /
`.json`, the criteria's word rules), QAC3 `READ.md`, QAC4 `PRIOR_ART.md`, MWD1 (`RESULT.md`, `README.md`,
`run/vc_r0_info.out` / `.json`), DR4MJ1 `RESULT.md` and `FROZEN_CRITERIA.md` (the J3 / J4 reason), MWR1 `RESULT.md` and
`mwr1_run.out` (the glide row), and the WBD1 kit (criteria, scripts, independent review and response). The numbers the note
will print were therefore seen before this file; the note is a re-statement, not a test, and says so.

The WBD1 review's findings this kit must not repeat: a statement stronger than its lane (each comparison is printed with
its error treatment beside it, never as a bare sigma); an undefined term; a caption number read from the wrong field; an
archive without the analysis code; a missing Gaia acknowledgement; labels on references that contradict their use; a
commit cited that is not on the public branch; Lean outputs not tied to the file compiled; a publish gate that checks
substrings; a refusal test blind to `io.open_code`; owner chat words in the archive.

## 1. Title (plain and descriptive)

"The Gaia DR4 Quasar Glide and the Circular-Orbit Acceleration at the Sun: a Quantified Excess" with the subtitle
"Information only: the measured glide against V_c^2/R0, under stated error treatments, with the checks made and three
readings at equal strength". Title and abstract claim no more than the numbers below.

## 2. Sources (read at origin/main 38e43279fa with `git show PIN:path`; each blob must equal the disk bytes)

- QAC1 `closure_2026_12_02/QAC1_quasar_solar_acceleration/`: `qac1_dr4.json` (glide, budget, l_max ladder, magnitude
  halves, direction, counts), `RESULT.md` (the |b| > 30 deg red-team value; the DR3 rehearsal against the EDR3 paper),
  `FROZEN_CRITERIA.md` (the 4 % floor's definition; the selection).
- QAC2 `closure_2026_12_04/QAC2_where_the_glide_excess_lives/`: `qac2_run.json` (split table, paired DR4 minus DR3,
  each release alone on the same sources, words, path 2, contamination), `qac2_run.out` (words verbatim), `RESULT.md`.
- QAC3 `closure_2026_12_04/QAC3_collaboration_glide_paper_read/READ.md` (PROVISIONAL): the Collaboration's sample, l_max,
  amplitude, direction, a_X with its error, the EDR3 difference statement, the conversion constant and its converted a_X.
- QAC4 `closure_2026_12_04/QAC4_glide_prior_art/PRIOR_ART.md` (PROVISIONAL): the printed expectation (EDR3 paper,
  6.98 +- 0.12 km/s/Myr, its inputs), the size of non-axisymmetric and external terms, the VLBI and other measurements,
  the statements of each paper, the "in print in words only" summary, the per-entry statuses and URLs (identifiers).
- MWD1 `closure_2026_12_03/MWD1_milky_way_decision_design/run/vc_r0_info.json` / `.out` (the record's own DR4 V_c(R0)
  with statistical and systematic errors, V_c^2/R0, at R0 8.122, 8.178, 8.275 kpc; frame v_y) and `RESULT.md` (section 5
  words: "Not a Gaia-only number", "self-built", the 259.5 km/s reference line).
- DR4MJ1 `closure_2026_12_03/DR4MJ1_milky_way_joint_odds/FROZEN_CRITERIA.md` (why the joint without the glide carries its
  word) and `RESULT.md` (the self-built statement). MWR1 `closure_2026_12_04/MWR1_milky_way_rar_from_dr4/mwr1_run.out`
  (the glide row's percentage above V_c^2/R at the nearest bin).
- Record-wide (cited by path and public commit, not archived): `closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1.zenodo.json`
  (creators block and licence), `WBD1_wide_binary_distance_2026.tex` (the Gaia acknowledgement and the two Gaia reference
  lines as WBD1 prints them), `closure_2026_12_04/WBD1C_reference_check/REFCHECK.md` (the acknowledgement's source text),
  `DR4FIRST1_record.json` and `DR4XA1_record.json` (the earlier DR4 DOIs for related identifiers).
Commits cited (each lane's criteria and result, the look-ups) are read with `git log origin/main` and must be ancestors of
origin/main; no local-only hash is printed. If a later origin/main changes a source, the pin is not moved silently: a dated
DEPARTURES.md entry records it.

## 3. What the note says, in this order (4 to 6 pages)

1. **Status paragraph, page one, before the summary:** information only; a re-statement of lanes whose numbers had been
   seen (QAC1's measurement was pre-registered before any quasar data; QAC2 is POST HOC); QAC2's frozen word NO WORD
   (split and release test) and its supplementary joint-fit word NO WORD, verbatim; MWD1's V_c(R0) row is information at no
   weight and rests on a curve self-built by this project; QAC1 also scored model bands, and those labels are not part of
   this note (it compares no theory of gravity); web-derived statements are PROVISIONAL.
2. **Summary:** the measured glide, the two expectations, the four differences with per cent and sigma under each error
   treatment, what was checked, and that the excess has been stated in words before.
3. **The measurement:** what the glide is (secular aberration drift of quasar proper motions: the barycentre's
   acceleration relative to the quasars, no distance needed); QAC1's selection, fit (l_max 3) and error budget; the
   Collaboration's value (PROVISIONAL) beside it with the fit differences (sample, magnitude cut, clipping, l_max).
4. **The expectation:** a circular orbit at radius R0 has radial acceleration V_c^2/R0; for a steady axisymmetric disc
   any theory of gravity gives this for the radial acceleration of a circular orbit, so the comparison does not depend on a
   theory of gravity. (i) The printed expectation (EDR3 paper, PROVISIONAL), with its inputs. (ii) The record's own DR4
   V_c(R0) (MWD1, self-built, not a Gaia-only number: it moves one-for-one with the frame's v_y), at three R0.
5. **The comparison table:** four rows (record glide vs record V_c^2/R0; record glide vs printed; Collaboration a_X vs
   printed; Collaboration a_X vs record V_c^2/R0), each with the difference, the per cent and the sigma under the error
   treatments defined in section 4 below; the R0 dependence of the first row; the glide read as a circular speed (MWD1's
   259.5 km/s line).
6. **What was checked:** QAC2's splits (largest |z|, the powered ones, the word, the power), path 2, l_max ladder,
   magnitude halves, |b| > 30 deg, DR4 minus DR3 on the same sources (and the share of the excess it equals), the
   contamination forward model's sign, the Collaboration's value against the record's (difference; the two are fits to
   largely the same data, so no sigma is printed for that pair), the Collaboration's EDR3-to-DR4 statement.
7. **Three readings at equal strength, deciding between none:** (a) the glide holds more than the axisymmetric radial
   acceleration (an acceleration of the Galaxy relative to the quasars, non-axisymmetric terms, a systematic in the quasar
   frame); (b) the circular speed or R0 is off; (c) the distance or frame conventions differ. Each with what the files say
   for and against it, at equal length. Then what the note does not show. Then why it matters to the record (DR4MJ1's
   reason; MWR1's glide row), without any model word.
8. **Prior work and credit:** the Gaia Collaboration paper and every entry of QAC4's per-entry status table, each with
   QAC4's own label (READ ON THE PAGE / PARTLY READ / NOT FOUND ...), and the statements QAC4 records, as the authors
   state them. The note says plainly that the excess has been stated in words before (the Collaboration's own sentence;
   VLBI and maser statements; the "high end" statement) and that what it adds is the quantification on DR4 values with the
   record's own circular speed and the splits. No discovery and no priority beyond that.
9. **Limits, lanes table (public commits), reproduction, acknowledgement (Gaia, character for character as WBD1 prints
   it), references, and the standard closing line** "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9
   stay ADOPTED. Adopts nothing." Those words appear nowhere else in the note.

Wording: the note's own prose never uses "confirm", "support", "rule out", "close(s)", "prove", "favour" or their
forms, and never says that the data favour or disfavour any theory, including the project's own. Every web-derived
statement carries PROVISIONAL on its line. Every term an outside reader meets is defined (glide, g_R, a_X, l_max, floor,
split, power, z, R0, V_c, frame v_y). The repository's address is not printed.

## 4. Error treatments (fixed here; every sigma in the note names one)

All accelerations in 1e-10 m/s^2 (km/s/Myr where both sides are in km/s/Myr). Errors combine in quadrature.
- **S, statistical only:** QAC1's formal glide error s_stat, and MWD1's statistical error of V_c^2/R0. (Only for the row
  where both sides give a statistical error separately.)
- **M, every measurement error the sources state:** QAC1's s_stat, s_lmax and s_mag (its budget without the floor);
  MWD1's statistical and systematic errors; the printed expectation's stated error (0.12 km/s/Myr); the Collaboration's
  bootstrap error (0.20 km/s/Myr; the paper states no separate systematic).
- **F, M plus QAC1's frozen 4 % model floor on the measured side** (4 % of the measured value; QAC1 froze it for the
  Sun's peculiar acceleration from non-axisymmetric pulls and the LMC).
Conversions: the printed expectation and the Collaboration's a_X go to m/s^2 with QAC3's constant 1 km/s/Myr =
3.16881e-11 m/s^2 (QAC3's own value of the converted a_X must be reproduced). The R0 of the record's row is MWD1's scored
frame, 8.178 kpc (the printed expectation's R0 too); 8.122 and 8.275 are printed as the R0 dependence.

## 5. Kit and checks

`GLN1_sources.py` (every number, word, text and reference read at the pin, sha256 of each blob, blob = disk),
`GLN1_facts.json`, `GLN1_note_body.tex` (filled by key), `GLN1_build.py` (facts, TeX -> PDF with tectonic offline in a
no-network sandbox, Lean and mutant compiled from `fable_independent_2026/lean_2026` without editing that project,
metadata, archive and manifest; ends "BUILD: FINAL" only if every check passes: 4-6 pages, certificate compiles with no
error and no sorry, mutant fails on every theorem), `GLN1.lean` / `GLN1_MUTATE.lean` (exact decimal literals = rationals;
every derived number the note prints: each difference, per cent, quadrature error and sigma as printed, the conversion, the
shares; `compile.txt` / `compile_MUTATE.txt` start with the sha256 of the file compiled), `GLN1_audit.py`,
`GLN1_publish.py`, `GLN1_publish_refusal_test.py`, `README.md`, `DEPARTURES.md` (append-only, only if needed).

Audit (must end "AUDIT: PASS"): A1 build FINAL; A2 facts re-read in a fresh process equal the facts file; A3 every
source's sha256 = blob at the pin = disk, the pin on origin/main, every commit named is an ancestor of origin/main, kit
sources = HEAD; A4 every lane word verbatim in its file; A5 derived values recomputed by the audit's own code; A6 every
printed needle re-formats from the facts and appears in the PDF text; A7 Lean literals = facts and printed roundings,
compile ties, compile clean, mutant fails on every theorem; A8 page one carries the status words and labels before the
summary; A9 no forbidden word in the note's prose, PDF or metadata, no home path, username or e-mail address in kit, PDF,
metadata or archive; the reserved words of section 3 item 9 only in the closing line; A10 archive = manifest = bytes,
owner-quoting and record-wide files cited at public commits and not archived, nothing under `_external_data/`, metadata a
NEW standalone record with WBD1's creators and licence and the earlier DOIs; A11 placement (the TeX equals the body
re-filled by the audit; every value placed with its own sigma; every line holding a web-derived key says PROVISIONAL);
A12 second extraction route for json values; A13 every decimal and 3+ digit integer in the PDF text is a needle, a fact
text or on a typed list with reasons; A14 references: every printed field verbatim in its QAC4 (or WBD1) entry, the label
QAC4's own; A15 page count, title in the PDF, DRAFT labels; A16 the Gaia acknowledgement character for character.
Twins that must bite: a wrong number; a wrong sigma; a missing PROVISIONAL label; a reference field that differs from the
look-up file; an unpinned source; plus a Lean literal moved, two values swapped, a forbidden word, a stray number, a
commit not on the public branch.

## 6. Archive

The lanes' files read and their analysis code (QAC1 `qac1_fit.py`, `qac1_redteam.py`, `qac1_redteam_vc.py`; QAC2
`qac2_common.py`, `qac2_forecast.py`, `qac2_run.py`; MWD1 `run/mwd1_vc_r0_info.py`), the two look-up files and the kit,
each scanned for home paths, usernames, e-mail addresses and owner chat quotes; a file that quotes the owner's chat words,
and the record-wide files, are cited by path and public commit instead. Nothing under `_external_data/` or any data
directory. A commit map gives each non-public hash inside an archived file its public twin.

## 7. Publish gate (never run here)

A NEW standalone record (no new-version flow), related in metadata to the record's earlier DR4 deposits as WBD1 has them.
`GLN1_publish.py` copies WBD1_publish.py's gates exactly and refuses, before any import of the HTTP helper or any token
read, unless: a dated owner decision file `OWNER_DECISION_YYYY-MM-DD*.md` in `closure_2026_12_04/`, dated not before the
kit's last commit, committed by itself (every commit that touched it touched only it) in a commit that descends from the
kit's last commit, with no negation of publishing, carrying exactly once the line
`DECISION: publish the quasar glide note GLN1 on Zenodo`; the build FINAL with the PDF's and archive's md5 as printed; the
audit re-run passing; every deposit and kit file committed at HEAD as on disk; no receipt yet. The refusal test runs with
sockets disabled, an audit hook on "open" and a guard on importlib, and must show zero network calls and zero token or
helper opens.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
