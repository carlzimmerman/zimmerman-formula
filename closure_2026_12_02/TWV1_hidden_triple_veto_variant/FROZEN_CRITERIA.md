# TWV1 frozen criteria: a public "hidden-triple veto" claim, run as a labelled variant on the registered DR4 catalogue

Written 2026-12-02, release day, at the owner's request ("Yes, set it up"). Committed alone, before any code of this
lane exists and before any veto count or fit of this lane is computed. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 stays ADOPTED. Adopts nothing. Information only: nothing here changes, replaces or labels the
registered DR4 wide-binary result.

## 0. The claim being tested (paraphrased; source is a public social-media post, not a paper)

A day-one DR4 analysis, posted publicly and stated by its author to be AI-assisted and preliminary, reports:
(a) DR3-style cuts give gamma about 1.15 on 1,367 pairs; (b) a veto using "7" DR4 multiple-star tables leaves 1,554
pairs with gamma 0.99 +- 0.04; (c) 4,819 pairs are rejected by that veto, and the rejected pairs alone trace a rising
"MOND-like" curve. The seven tables are not named. Its code and catalogue are not public at this writing. This lane
cannot reproduce that analysis. It asks a narrower question that our own data can answer.

## 1. The question

On the registered DR4 primary catalogue (Section 2), how many pairs can ANY veto built from DR4 multiple-star tables
remove, and what does the frozen pipeline give on what is left?

## 2. Base catalogue (read only)

`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv`, 7,416 pairs, sha256
`43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3` (G8_primary_build.json). The code refuses any
other hash. Reference fit lines are read from the committed release log
(`release_2026_12_02/pipeline_dr4.log` at origin/main): canonical 1.1375 +- 0.0475, alt 1.1575 +- 0.0487.
That catalogue already passed the registered NSS screen (cut 12: 16 DR4 tables; 9,543 -> 8,951 pairs in the cut flow).

## 3. Flag tables (read only)

All 19 id files under `real_research/data/widebinaries/dr4_extract/nss_ids/` as they stand at this commit: the 16
tables cut 12 counts, plus `nss_masses`, `nss_multiplicity` and `optical_pair`. A star is flagged if its source_id
appears in `source_id` or, where the file has it, `source_id_secondary`. The code records each file's sha256 at run
time; a file that changed since this commit is reported by name and the run stops.

Not held locally, so NOT covered: `gbms_multiples`, `vari_eclipsing_binary`, `vari_compact_companion`,
`nss_epoch_flags` (DataLink only), and any non-table veto (RUWE thresholds, excess noise, proper-motion anomaly).
Any such veto in the public claim is outside this lane.

## 4. Rows (all VARIANT, information only)

- **V0 per table.** For each of the 19 files: components flagged, pairs removed (either star flagged). Counts only.
- **V1 union bound (headline).** Remove every pair where either star is flagged by ANY of the 19 files. Print N removed,
  the fraction of 7,416, and the frozen pipeline's fit per footing on what remains (VET1's child-fit path,
  `vet1_rows.py` imported by path with its sha256 checked, unedited; its heavy-job gate applies). Print
  shift = (gamma_V1 - gamma_ref) / sigma_ref with VET1's words (line 2.0; N >= 1000 or NOT EVALUABLE).
  Because V1 is the union, any veto built only from tables among these 19 removes at most V1's pairs from this
  catalogue. This bound is the lane's main statement.
- **V2 rejected only.** The V1-removed pairs alone, fitted the same way, if N >= 1000; otherwise NOT EVALUABLE and
  only N is printed. (The public claim's 4,819 rejected pairs cannot be matched if V1 removes fewer than 1,000.)
- **V3 random-removal null.** Keep a random subset of the 7,416 pairs of size 1,554 (the public claim's kept N),
  5 draws, seed 20261202 + k. Fit each; print the spread of gamma-hat and sigma_fit per footing. This shows what a
  sample of that size gives by chance alone from our catalogue. No word.

## 5. Statements allowed, fixed now

- If V1 removes at most 10 % of 7,416 pairs: "On the registered DR4 catalogue, no veto built from the 19 DR4
  multiple-star tables we hold can remove more than N (P %) of the pairs. A veto removing about three-quarters of a
  sample is therefore not a table veto on a catalogue like this one; the difference lies in the base selection or in
  vetoes outside these tables." Plus the V1 fit lines and word.
- If V1 removes more than 10 %: print the count and fit lines with the word only; no sentence about the public claim.
- In every case: the registered result is unchanged; no theory verdict; statistical error only.

## 6. Twins and checks (no DR4 fit needed)

- **T1 (bite).** Plant a synthetic flag file holding one star of 100 randomly chosen pairs (seed 20261202) beside the
  real files; the union must remove exactly 100 more pairs than V1 if those pairs were not already flagged (computed
  exactly). PASS required.
- **T2 (mutant).** `TWV1_MUTATE=1` makes a pair removed only if BOTH stars are flagged; T1 must then FAIL.
- **C1.** The base catalogue's hash equals Section 2's; else stop.
- **C2.** V0 counts summed with overlaps removed equal V1's count (union identity check).

## 7. Order

1. This file, committed alone. 2. Code + T1/T2/C1/C2, committed. 3. V0, V1 counts, then fits V1, V2, V3 (queued behind
the heavy-job gate), committed as produced. 4. A RESULT.md stating Section 5's sentence. No public reply is posted by
this lane; any public text is the owner's.
