# WBD1 frozen criteria: a short standalone note on the distance dependence of the Gaia DR4 wide-binary excess (DRAFT, NOT PUBLISHED)

**Status: FROZEN when this file is committed alone, before the facts file is built.** DRAFT, NOT PUBLISHED. Nothing is
deposited; Zenodo is never contacted; no token is read; no network. Publishing is the owner's act and needs his separate
word, recorded as in section 7. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts
nothing. No registered label changes. This kit makes no new measurement: every number is read from the lanes' committed
files; a number not in those files is left out and listed in the README.

## 0. What was known before this file

The three source lanes' RESULT.md, DEPARTURES.md, FROZEN_CRITERIA.md and json / out files (below) were read in full, with
the prior-art file DR4WBP1 PRIOR_ART.md, the context results named in section 1, and two earlier kits (OORT1E, KIL1) with
their independent reviews and responses. The faults those reviews found that this kit must not repeat: an undefined core
selection or term; a frozen word missing or printed after an information reading; readings not at equal strength; a lane
figure without its footing label; an audit that cannot see a misplaced or swapped number, a value from a wrong json key, a
stray integer, or a reference field the look-up did not see; a publish gate that checks substrings; a refusal test blind
to `io.open_code`; an archive carrying the owner's chat words; commits cited that are not on the public branch; Lean
outputs not tied to the file compiled.

## 1. Sources (read at origin/main f0d7a2c8d1 with `git show PIN:path`; each blob must equal the disk bytes)

Lanes (all under `closure_2026_12_04/`):
- `DR4FA1_faintness_or_acceleration/`: `fa1_words.json`, `fa1_words.out`, `fa1_results.json`, `RESULT.md`,
  `DEPARTURES.md`, `FROZEN_CRITERIA.md`.
- `DR4FA2_near_far_difference_replication/`: `fa2_results.json`, `fa2_results.out`, `fa2_twins.out`, `RESULT.md`,
  `DEPARTURES.md`, `FROZEN_CRITERIA.md`.
- `DR4TD1_distance_trend_and_companion_model/`: `td1_results.json`, `td1_results.out`, `td1_twins.json`,
  `td1_twins.out`, `td1_second.json`, `RESULT.md`, `DEPARTURES.md`, `FROZEN_CRITERIA.md`.
Prior art: `DR4WBP1_wide_binary_distance_prior_art/PRIOR_ART.md` (PROVISIONAL web look-ups).
Context (short texts only): `closure_2026_12_03/DR4PZ1_parallax_zero_point_propagation/FROZEN_CRITERIA.md` (the
definition of the scaled velocity and of the conditioned Newton skies), `closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/FROZEN_CRITERIA.md`
(the definition of the bare-law template H2), `closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_note_body.tex`
(the earlier note's near-far sentence), the two earlier records' DOIs from `DR4FIRST1_first_measurements_kit/DR4FIRST1_record.json`
and `DR4XA1_excess_anatomy_note/deposit/DR4XA1_record.json`, and the author block and licence from
`closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1.zenodo.json` and `KIL1_note_body.tex`.
Commits cited (criteria, code, pre-data outputs, result of each lane; the prior-art commit; the earlier records' commits) are
read with `git log origin/main` and must be ancestors of origin/main; no local-only hash is printed.

## 2. What the note will say, in this order (at most 5 pages)

1. **Status paragraph, page one, frozen words first, exact forms:** DR4FA1 per-sample words (U and V, canonical and alt,
   as `fa1_words.json` gives them, each a NO WORD) and its second-question word U AND V DIFFER (both footings); DR4FA2
   REPRODUCED, THE DIFFERENCE SURVIVES EVERY CHECK, SMOOTH TREND (both footings); DR4TD1 Q1 the lane's NO WORD form (second
   path failed) with the rule-alone reading after it labelled as such; DR4TD1 Q3 NOT SEPARABLE (no power) for the slight
   boost TP6 and BELOW IT for the bare law, each per footing. Then: POST HOC and not blind (as the lanes state);
   information only; kappa = 1/2 and 5.41 FITTED; footings never pooled; nothing adopted; no registered label changes;
   cold dark energy is a gravitating field component, never a particle.
2. **Summary** a wide-binary reader can use alone. It opens with what is in print (PRIOR_ART.md, READ ON THE PAGE entries;
   PARTLY READ entries only for fields seen, labelled): companion contamination is expected to grow with distance; several
   groups restrict to nearby samples for that reason; two papers compare two distance limits (Chae 2023, 80 and 200 pc;
   Hernandez 2023, 125 pc and a 125-170 pc comparison sample); a third (Cookson et al. 2026) only from the part of its page
   read. Then what this note measures: a profile in nine distance slices at fixed acceleration and fainter-star absolute
   magnitude; the companion model slice by slice; the calibrated zero-distance limit.
3. **Samples, statistic, mock skies, matching** in plain words: U (< 250 pc) and V (250-500 pc), their wide pools
   (2-30 kAU), the scaled velocity vtilde, the conditioned Newton mock skies (64 per sample), cell Delta, D_UV and its
   weights; footing-free statistic (said once).
4. **Result 1:** D_UV (DR4FA2 and DR4FA1), the information variants, every check run (parallax zero point Z1-Z7 and ZS and
   the zero crossing; apparent magnitude; E1a, E1b, E2b, E4, E5, E6; information E2a, E3, E7) with what each changed, and
   the two pipeline differences that could not be equalised (R_chance field densities, cut 13's neighbour window); the
   nine-slice profile and the four-slice differences with z and the D-FA2-01 widened z.
5. **Result 2:** the companion model slice by slice for the wide pool, the close pool (0.3-2 kAU) and the rise; the lane's
   word is NO WORD because the second path missed its tolerance (main +0.0319, second +0.0508, tolerance 0.0180); then the
   rule-alone reading, the corners and F_hi, the residuals, the slope; the mechanism (kept companion fraction by slice,
   first-draw vetoes, resolved share) and the ablations NV / NR / DF; the assumptions the trend depends on.
6. **Result 3:** the zero-distance limit (L1 headline; L2, D, D2 as information), the calibration means for Newton,
   companions only, TP6 + companions and BL + companions per footing; the words per template and footing; the
   information-only distances (z against each calibrated limit), labelled as information and as dependent on the companion
   model; the power statement (sep from the power table and from the data words, both labelled; P_AT; false-AT rates).
7. **Two readings at equal strength** in a table, each with what speaks for it and against it in the lanes: (a) the excess
   and its distance trend are ordinary companions and measurement under Newtonian gravity; (b) a distance-independent
   change of gravity sits under a distance-dependent contaminant. Then **what the note does not show**: it grades no
   outside paper's result; it does not test the registered slight boost (NOT SEPARABLE, no power); the companion model is
   provisional; the close pairs are not reproduced by it; nothing here is blind.
8. **Prior work and references** only from PRIOR_ART.md entries READ ON THE PAGE (PARTLY READ: fields seen only,
   labelled), each statement limited to what that file records, as the authors state it, never graded; the list rests on
   one web look-up and needs a second check (said in the note).
9. **Framework context** (short): TP6 and BL per footing, a0 per footing. **Limits. Lanes table with public commits.
   Reproduction.**

Wording: the note's own prose never uses "confirms", "supports", "rules out", "closes" or "proves" (or their forms);
"cold dark energy" never a particle or cold dark matter; every footing-dependent number printed for both footings with
its label; every term an outside reader meets is defined (vtilde, g_N, kAU, cell, Delta, D_UV, slice, wide / close pool,
rise, mock sky, companion, RUWE, ipd, frozen word, departure, footing, TP6, BL). Title and abstract claim no more than
the lanes' words. Author block and licence: KIL1's exactly; no other personal detail.

## 3. Numbers the note carries (key family -> file; json by key, md / out by pattern)

- `fa1.*`: words per sample / footing and U-V (`fa1_words.json`, verbatim in `fa1_words.out`); D_UV, sigma, power, the
  faintness plant's expected D_UV (`fa1_words.json` UV); rows AmA, G_m, S_m for V and U (`fa1_results.json` rows); the
  TP6 plant's D_UV and G_m expectations (`DR4FA1/RESULT.md`).
- `fa2.*`: Q1 D1, sigma, z, word, information variants; Q2 E1a-E7 values, sigmas, kept counts; Q3 Z1-Z7, ZS, grid zero
  crossing and sigma; Q4 D_abs, D_app, kept fractions; Q5 d01, d12, d23, d03, C (value, sigma), word, nine-slice levels
  and sigmas, four-slice levels; overall word (`fa2_results.json`); D-FA2-01 scatter factors (`DEPARTURES.md`); e_TP6
  per footing (`RESULT.md`); sample and pool sizes, c1, the parallax-consistency truncation shares, P4 / P5 texts, cut
  list (`FROZEN_CRITERIA.md`).
- `td1.*`: Q1 central / HI / LO / F_hi model D_UV, SEM, f, its error, z, words; second-path main / second / SEM and the
  tolerance constants (`td1_results.json`, `td1_second.json`, `FROZEN_CRITERIA.md` section 6); Q2 data levels and sigmas,
  central model levels and SEMs, residuals and sigmas for wide / close / rise, overall residuals, D_UV residual; slopes
  (data, central); ablations NV / NR / DF; DIAG per slice (pair fraction, first-draw vetoes, resolved share, added
  velocity); slice distances (`td1_twins.json` X); Q3 limits (L1, L2, D, D2 for wide; L1 close and rise), calibration
  means and SEMs, zN, zC, per-template words, sep, zT; power sep, P_AT, false-AT (`td1_twins.json` POW); TW-T counts;
  detector and population texts (`RESULT.md` caveats); D-TD1-01 item 5 (`DEPARTURES.md`).
- `wbp.*`: reference fields and statuses, and the statements the note makes about each paper (`PRIOR_ART.md`).
- `ctx.*`: vtilde definition and the conditioned skies' cuts (DR4PZ1 criteria); H2 (DR4SX1 criteria); DR4XA1's
  sentence; the two DOIs.
- Derived (this kit's arithmetic only, recomputed by the audit with its own code): percentage changes of D_UV under each
  check; Q4 fall and its percentage; the zero crossing over the Z1 shift; D_UV / sigma; widened z (z / max(1, factor));
  step contrast recomputed from d01, d12, d23; data minus model and its z; f; second-path difference and tolerance;
  ablation shares; companion-fraction ratio far / near; counts of Q3 words by template; residual z by slice.

## 4. Audit (WBD1_audit.py; must end "AUDIT: PASS") and planted-error twins (each must make it fail)

A1 build FINAL. A2 facts re-read in a fresh process equal the facts file. A3 every source's sha256 = its blob at PIN =
the disk bytes; PIN is origin/main or its ancestor; every commit the note or manifest names resolves and is an ancestor
of origin/main; kit sources equal HEAD. A4 every lane word appears verbatim in its file. A5 derived values recompute (own
code). A6 every printed needle re-formats from the facts and appears in the PDF text. A7 Lean literals equal facts and
printed roundings; `compile.txt` / `compile_MUTATE.txt` start with the sha256 of the file compiled, equal to that file;
the certificate compiles (no error, no sorry); the mutant fails on every theorem. A8 page one carries the status
paragraph's frozen words and labels in the order of section 2 item 1 (frozen words before the first information reading).
A9 no forbidden word in the note's own prose, the PDF text or the metadata (lane words and reference fields removed
first); no home path, e-mail address or username in the kit, the PDF, the metadata or the archive. A10 archive = manifest =
bytes; owner-quoting files cited by path and public commit, not archived; metadata standalone, KIL1's creators and
licence, related to both earlier DOIs. A11 placement: the generated TeX equals the body re-filled by the audit's own
formatting; footing rule (every line holding an alt / TP6a / BLa key holds its canonical twin earlier and the words
canonical and alt); sigma rule (each `value \pm sigma` pair is a value and its own sigma). A12 second extraction route for
json values with the audit's own key map. A13 every decimal and every integer of 3+ digits in the PDF text is a printed
needle, a fact text, or on a short typed list with reasons. A14 references: each printed field appears verbatim in
PRIOR_ART.md inside its entry; status READ ON THE PAGE, or PARTLY READ with the label printed; the note says the list
rests on one look-up. A15 at most 5 pages; the metadata title appears in the PDF text; the README banner and the metadata's
`built_from` say DRAFT, NOT PUBLISHED.

Twins: T-a a number; T-b a word; T-c a sign; T-d a source hash; T-e a value from a wrong json key (facts and fresh agree);
T-f two values swapped in the TeX; T-g a footing label swapped (alt placeholder before its canonical twin); T-h a forbidden
word; T-i a stray number in the PDF text; T-j a reference field the look-up did not see; T-k a Lean literal moved; T-l a
commit not on the public branch (a local-only hash).

## 5. Lean certificate (WBD1.lean; no shared Lean project file edited)

Theorems over facts (tagged `/- fact KEY -/`) and printed roundings (tagged `/- printed ... -/`), `norm_num` only:
reproduction within DR4FA1's sigma; D_UV / sigma as printed; each check's percentage change as printed and below one
third (THE DIFFERENCE SURVIVES EVERY CHECK); the Q4 fall as printed; zero crossing over the Z1 shift as printed; step
contrast = d12 - 0.4 (d01 + d23) and C / sigma < 2, d03 / sigma >= 2, d01, d23 > 0 (SMOOTH TREND); widened z as printed;
second-path difference above its tolerance (NO WORD); model f and data-minus-model z as printed; F_hi within 2 sigma;
ablation shares as printed; companion fraction far / near as printed; overall residuals as printed and the wide one
within 1 sigma; Q3 words follow the frozen rule from sep, zT (|sep| < 3 -> NOT SEPARABLE; zT <= -2 -> BELOW IT) per
footing; zN, zC as printed; the limit ordering N < data < companions < TP6 < BL per footing. A mutant negating every
theorem must fail on every theorem. `compile.txt` is tied to the sha256 of the file compiled.

## 6. Kit files

`WBD1_sources.py`, `WBD1_note_body.tex`, `WBD1_build.py` (facts json, TeX, PDF with tectonic offline in a no-network
sandbox, Lean and mutant compiled in a no-network sandbox, metadata, archive and manifest), `WBD1_audit.py`,
`WBD1_publish.py`, `WBD1_publish_refusal_test.py`, `README.md`, `DEPARTURES.md` (append-only). Python runs as
`caffeinate -i nice -n 17 python3 -I -B`, at most 2 processes.

## 7. Publish gate (never run here)

A NEW standalone record related in metadata to 10.5281/zenodo.24808043 (DR4FIRST1) and 10.5281/zenodo.24798824
(DR4XA1). `WBD1_publish.py` refuses before any import of the HTTP helper or any token read unless: a dated owner decision
file `OWNER_DECISION_YYYY-MM-DD*.md`, dated not before the kit's last commit, committed by itself (every commit that
touched it touched only it) in a commit that descends from the kit's last commit, with no negation of publishing
anywhere, carrying exactly once the line `DECISION: publish the wide-binary distance note WBD1 on Zenodo`; the build
FINAL with the PDF's and archive's md5 as printed; the audit re-run passing; every deposit and kit file committed at HEAD
as on disk; no receipt yet. The refusal test runs with sockets disabled, an audit hook on "open" and a guard on
importlib, and must show zero network calls and zero token or helper opens.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
