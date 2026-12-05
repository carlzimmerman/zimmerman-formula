# WBN1 independent review: "Gaia DR4 wide binaries, day three" (draft kit)

Reviewer: an independent session that did not write the kit. Read-only everywhere except this file and a git-ignored
scratch folder (`closure_2026_12_05/WBN1R_review_scratch/`). No network, no publishing, `WBN1_publish.py` never run.
Kit reviewed at local commit 43e102c3a6 (kit commits 06a1b7c08a, de4456d58a, 43e102c3a6); the note's pin is 9813359093.

**Counts: 3 MUST FIX, 10 SHOULD FIX, 9 NOTE.**

Read: README.md, README_FOR_READERS.md, every page of the PDF (and `pdftotext -layout`), the TeX, `data/facts.json`,
`data/*.csv`, `WBN1_zenodo_metadata.json`, `unzip -l` of the archive (27 members) and the unzipped archive, all four PNG
charts, `wbn1_sources.py` / `wbn1_audit.py` (structure and the A10 check). The source files were opened directly in the
eight lanes, the release-day outcome map, DR4CS1, the DR4 verdict page, DR4WBA's audit, the DR4LIT scans, the owner
decision files and the DR4EA1 departures.

TeX line numbers below are `WBN1_dr4_wide_binaries_day_three_2026.tex`; page numbers are the PDF's.

---

## MUST FIX

### M1. The title's day count contradicts the record's own usage (title, p. 1; tex line 16; metadata title; both READMEs)

The record counts the release day (2026-12-02) as day one: `closure_2026_12_03/DR4LIT3_post_release_scan_day_two/SCAN.md`
is "day two" (scan 2026-12-04 01:30-02:00 UTC, i.e. the evening of 3 December Eastern) and
`closure_2026_12_04/DR4LIT4_post_release_scan_day_three/SCAN.md` is "post-release literature scan, day three", scanned on
**2026-12-04**. Every lane in the note was committed on 2026-12-05 (earliest DR4PG3 07:33:17, latest DR4RVV1 15:25:52,
UTC-5; all still 2026-12-05 in UTC). By the record's count that is day four. A permanent title that disagrees with the
same author's earlier dated records invites the question of which date is wrong.

Correction: retitle to "Gaia DR4 wide binaries, three days after release" (or "day four"), in the TeX title, the
metadata `title`, README_FOR_READERS line 3, the kit README, and (optionally) the file names. Keep "5 December 2026".

### M2. Section 7, "When it was fixed" (p. 8 bottom to p. 9 top; tex lines 379-386): the stated order of the owner's fetch decision is not what git shows

The note says: "The owner's decision to fetch the epoch RVs came after, in 0d0187a313 at 15:28:17". Git shows:

| time (2026-12-05, UTC-5) | commit (public) | what | reached origin (local remote-tracking reflog) |
|---|---|---|---|
| 14:56:18 | ab41d47cde | `OWNER_DECISION_2026-12-05d_EPOCH_RV_ASTROMETRY_FETCH_GO.md`: the owner's "Yes, GO" **to fetch the epoch RVs** (and epoch astrometry); results post hoc "unless a new frozen criterion is committed first, before any fetched value is read" | 14:56:30 |
| 14:59:14 | c65bbedea6 | `OWNER_DECISION_2026-12-05d_EPOCH_FETCH_CORRECTION.md`: the RV half is new scope, sequenced by the epoch chat; the coordinating session "is freezing the RV-stability veto's criteria ... before any fetched epoch RV is read" | 14:59:26 |
| 15:01:23 | e878d18e8e (parent c65bbedea6) | DR4RVV1 FROZEN CRITERIA (same blob as unpublished ac219a7d95) | 15:03:42 |
| 15:04:21-15:20:51 (dates carried over from the unpublished originals) | 6e72b99819 D1, 42e08c03af, b559b5a1bd D2, 41826cbd9c, 54aa01939b D3, 81f9443f91 forecast, 97dfe461ba D4, 41e5f89d49 scorer (same blob as 06e56132ce), 77cfaa3f9e RESULT | replayed: 6e72b99819's parent is 32ba9122d5, dated 15:22:00 | 15:22:44 |
| 15:28:17 | 0d0187a313 | `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-05e_DR4EA1_EPOCH_RV_FIRST.md`: the owner's **queue-order** answer "RV first" (pause phase A, run the RV fetch first); raw RV files land unread until DR4RVV1's order allows (cites origin 77cfaa3f9e) | 15:28:24 |
| 15:25:39 / 15:25:52 (carried-over dates) | 12a9e52244 D5, 463675b24c scorer header | **children of 0d0187a313** in the public history | 15:29:49 |
| 15:43:34 | 9813359093 | the pin | 15:44:53 |
| 16:08:44 | 3146531d75 | DR4EA1 D-EA1-L13: first commit of the RV fetch code; "Format probe refused at 20:54 UTC"; only the source_id column is to be parsed | 16:08:50 |

So: (a) the decision **to fetch** came five minutes **before** the criteria, not after; what came after is the decision on
**when** to run the fetch. (b) D5 and the scorer's D5 header sit after 0d0187a313 in the public history, although their
printed times are earlier: the times the note prints ("All times are commit times", tex line 351) are the dates the
replayed commits carried over from the unpublished originals, not when the public commits were made. (c) What the history
does support, and supports strongly: the criteria (public from 15:03:42) and the scorer (public from 15:22:44) preceded
the "RV first" decision, and at the pin no epoch-RV fetch code had even been committed, so no epoch RV can have been read.
The abstract's sentence ("frozen, with its scorer, before any epoch radial velocity was read") is true and can stay.

Exact replacement for tex lines 383-386 (from "Each departure ..." to "... allows."):

> Each departure, and the lane's result file, states that no epoch-RV value existed when it was written. The owner had
> approved the epoch-RV fetch at 14:56 (ab41d47cde), with results post hoc unless a frozen criterion was committed before any
> fetched value was read; the criteria followed at 15:01 and the scorer at 15:19. The owner's decision on when to run the
> fetch ("RV first", 0d0187a313, 15:28) came after the scorer and orders that the raw RV files land unread until the lane's
> own order (converter, calibration, counts, then one scoring run) allows; D5 and the scorer's D5 header were placed after
> it on the public branch. At the pinned commit no code to fetch epoch RVs had been committed. Times are the commits'
> recorded dates; the replayed commits keep the dates of their originals.

and change "All times are commit times on 2026-12-05 (UTC-5)" (tex line 351) to "All times are the commits' recorded
dates on 2026-12-05 (UTC-5); replayed commits keep their originals' dates." Add ab41d47cde as a fact (with
`OWNER_DECISION_2026-12-05d_EPOCH_RV_ASTROMETRY_FETCH_GO.md`) so the audit's A10 checks it.

### M3. Section 5 and abstract (4): the missing-RUWE and ipd statements give an extract artefact as the cause and present DR4's documented data model as a finding (p. 1 abstract item 4; p. 5-7; tex lines 38-41, 230-246, 291-295; Zenodo description item 4)

The record already holds DR4's own data-model text, quoted on release day in
`closure_2026_12_02/DR4WBA_wide_binary_chain_audit/AUDIT.md` (lines 73-86, at the pin):
- DM-gs `ruwe` is "set to null for sources that only have a two-parameter solution, as well as sources for which the
  astrometry is stemming from gaia_source_environment, crowded_field_source, nss_two_body_orbit, nss_vim_fl,
  nss_multiple_orbits, and for non-Jerk solutions stemming from table nss_acceleration_astro"; about 93.6 million
  gaia_source rows have a parallax and no RUWE; DM-asa keeps an AGIS `ruwe` for the same source_id;
- DM-gs `ipd_frac_multi_peak` "is zero when the astrometry originates from any module other than AGIS".

Against that, the note says:
1. "ipd_frac_multi_peak reads 0 for 100 % of missing-RUWE stars ... because the integer column has no null marker there"
   (tex line 244). The zero is DR4's documented value for non-AGIS astrometry, not (or not only) a FITS null-marker
   artefact. DR4RW1's own INVENTORY says only that a null "most likely reads as 0". The practical advice "Check how a
   missing ipd_frac_multi_peak is stored in your extract ..., since a null read as 0 passes any ipd cut" (tex line 293)
   points readers at the wrong cause.
2. "In DR4, a missing RUWE is common (10 to 16 % of stars), goes with DR4's own astrometric non-single-star lists (68 % ...)"
   (abstract; section 5). The rates were measured on the project's volume extracts (shell: parallax > 1.75 mas; inner:
   parallax > 3.5 mas, |b| > 10 deg, parallax_over_error > 5, parallax_error < 2 mas), and the NSS association is what the
   data model prescribes (NSS-module astrometry has a null gaia_source RUWE). Presenting it as an empirical link
   ("New in this lane" in DR4RW1) to working astronomers, without the data-model sentence, is the first thing a Gaia
   specialist would flag, and it hides the useful advice: the AGIS RUWE exists in `all_source_astrometry`.

Corrections:
- Abstract item (4), replace with: "(4) In the project's DR4 extracts a RUWE is missing for 10 to 16 % of stars, as DR4's
  data model prescribes for astrometry from modules other than AGIS (non-single-star, crowded-field and environment
  solutions): 68 % of listed astrometric non-single-star candidate components lack one, against 6.9 %, and such stars
  carry ipd_frac_multi_peak = 0 by DR4's definition, so they pass an ipd cut."
- Section 5 title: "What a missing RUWE means for DR4 pair cuts".
- Tex line 233 onward: say "in the project's extracts (parallax > 1.75 mas; inside, parallax > 3.5 mas and |b| > 10 deg)".
- Tex line 244: replace "because the integer column has no null marker there" by "as DR4's data model sets it for
  astrometry from any module other than AGIS (the extract's integer column also has no null marker)".
- Practical advice: "Treat a missing RUWE as information: in gaia_source it marks astrometry from a non-AGIS module
  (non-single-star, crowded-field or environment solutions); the AGIS RUWE is kept in all_source_astrometry. Such stars
  carry ipd_frac_multi_peak = 0 by definition, so an ipd cut does not screen them." Keep the angular-separation and
  veto-by-stage advice.
- Cite DR4WBA's quotation of DM-gs as the source line in facts.json; mark it PROVISIONAL if the record so marks it.
- Same changes in the Zenodo description item (4) and README_FOR_READERS ("What to keep in mind", third bullet).

---

## SHOULD FIX

**S1. "Separates the two readings by about 1.9 / 2.8 sigma at best" (abstract tex line 43; section 8 tex line 403; Zenodo
description item 6; README_FOR_READERS).** S is H_B against H_N = P-DR4 only (DR4RVV1 RESULT.md lines 72-80). Against
P-C it is 1.69 / 2.05; against the HI corner, the companion population that reaches the registered value, 0.32 / 0.49
(chart 4 shows P-HI overlapping H_B). "At best" is also wrong in number: the high scanning case gives 2.01 canonical and
the archive ceiling about 2.0 / 3.0. Replace with: "its forecast separates the registered-size boost from DR4-rate
companions by S = 1.90 / 2.82 (central case; about 2 / 3 at the archive's ceiling); against the high companion corner it
has no power (S 0.3 / 0.5)."

**S2. Section 4 and abstract item (3) (p. 5; tex line 205).** "Under the measured laws the edge reads 1.566 to 1.581":
1.5663 is the thermal value; under the measured laws E is 1.5751-1.5812 (DR4TS3 RESULT.md lines 61-64). And under the
central measured law every E word is NO WORD because the Newton known answer failed (Newton skies 1.4095 +- 0.0013 against
sqrt 2; RESULT.md line 46). The abstract's "beyond the central companion model under every eccentricity law tried" needs
"(under the central law the edge's known answer failed, so its word is NO WORD)". Change tex line 205 to "Under the
measured laws the edge reads 1.575 to 1.581 (thermal 1.566)" and add the failed check.

**S3. Section 2 omits that T2 is the frozen-rule P-DR4 (p. 2 table and text).** DR4TIA1 D2 (3ee3c8df5d, before any
blind sky) redefined P-DR4's target after finding that 2,071 of the frozen target's removals were missing RUWE; read
literally, the frozen rule gives sf 2.01, which is T2 (RESULT.md line 35: "T2 = P-C x 2 = the frozen-rule P-DR4"), and T2
reaches the registered value (1.195 / 1.200). The lane reports it "under both names"; the note gives only "twice central".
Add after the table: "T2 is also the population the frozen rule would have called P-DR4 (sf 2.01); departure D2,
committed before any injected sky, re-targeted P-DR4 on pairs whose stars have a RUWE (sf 0.79)." Also state the lane's
caveats that its veto check is "a coarse factor-2 band" and that its ipd, triple and parallax-consistency rows are not like
for like with DR4's counts (RESULT.md lines 90-93, 110-112), since the NO WORD for P-HI and T2 rests on that check; and
that one smoke-test sky of P-C was seen before the blind run (D1).

**S4. Section 3 (p. 3-5): T1 and T5 repeat earlier findings on the same velocities.** DR4TS1 RESULT.md lines 53-62:
T1 "matches DR4HC1 H1 (+0.054 +- 0.022 on the registered catalogue)"; T5 "extends DR4PMA1 (... +3.02 sigma ...)". The note
says the forecasts were made "before reading the data", which is true of the lane, but the readers should know that the
two statistics were already known in kind. Add one sentence naming DR4HC1 and DR4PMA1.

**S5. Section 5 scope words (p. 6; tex lines 233-240).** "15.9 % inside 250 pc" is the extract with parallax > 3.5 mas
(to about 286 pc), |b| > 10 deg, parallax_over_error > 5 (DR4RW1 INVENTORY.md lines 10-15, 42-43). "34.1 % for stars with
a neighbour within 2 arcsec" is the missing rate by the nearest OTHER EXTRACT star (parallax > 1.75 mas), for 6,218,933
stars at G < 17, |b| > 14.5 (INVENTORY lines 65-74); neighbours outside the extract are not counted. Say both. (The
Zenodo description's "with neighbours within 2 arcsec (34.1 %)" needs the same words.)

**S6. Section 5 "Two readings" (p. 7; tex lines 299-301).** The boost reading cites "wide-pair components show a smaller
RUWE >= 1.4 share than isolated field stars" without the lane's caveat in the same paragraph: "Part of this is the record's
own selection: cut C4, parallax consistency, removes companions that disturb the parallax ... This lane did not separate
that part" (DR4RW1 RESULT.md lines 157-159). Add it.

**S7. Metadata related identifiers (`WBN1_zenodo_metadata.json`).** The PDF (p. 2) and README_FOR_READERS cite the
registered results record 10.5281/zenodo.24763220 (DR4RES1 v2.0, `closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_record_v2_0.json`),
but `related_identifiers` lists only GEX1, DR4FIRST1, DR4XA1 and WBD1. Add 24763220 ("references"). Extend audit A7 to
require every DOI printed in the PDF.

**S8. Section 7 header "[PRE-REGISTERED (no data read)]" (p. 8; tex line 326).** The forecast read on-disk catalogue
columns and the pair velocities are catalogue values already read (the section says so). Change to
"[PRE-REGISTERED (no epoch-RV value read)]".

**S9. The archived scorer's guard needs a commit that is not public.** `rvv1_lib.py` line 30 sets
`CRITERIA_COMMIT = "ac219a7d95"` and `rvv1_score.py` line 37 refuses to run unless that object exists. ac219a7d95 exists
only on the local, unpublished side (not an ancestor of origin/main); a reader with a clone of the public repository would
see "criteria commit missing: refusing". The note and README_FOR_READERS disclose the hash difference but not this
consequence. Add one sentence: "The scorer's guard names the pre-replay hash ac219a7d95; on the public history it must be
pointed at e878d18e8e (same file contents) by a recorded departure before the scoring run."

**S10. Disclose what the project's own adopted form predicts for these pairs (section 1, p. 1-2).** The record's DR4
verdict page at the pin (`closure_2026_12_03/GAIA_DR4_VERDICT_PAGE_2026-12-03.md` line 31) says for the 250 pc wide binaries
"form B and LCDM both predict 1.000". The note says only that "the registered boost templates come from the project's own
acceleration law", which lets a reader assume the author's current theory predicts the boost. Add: "The project's
currently adopted form predicts 1.000 for these pairs; the boost templates are the registered law-first rows."

---

## NOTE

- N1. Section 7 (p. 8): "of which at most 3,772 have RVs at all" -> "at most 3,772 have both stars at G_RVS <= 14, where
  DR4 computes epoch RVs" (DR4RVV1 RESULT.md line 86; decision 0d0187a313).
- N2. Section 1 (p. 2): "about 2 sigma above that shell's own Newton reference": canonical +2.00, alt +1.63 / +1.77
  (DR4CS1 RESULT.md table). Say "1.6 to 2.0 sigma".
- N3. 10.5281/zenodo.24763220 is the version DOI of DR4RES1 v2.0; the concept DOI is 10.5281/zenodo.24760340.
- N4. "the pre-registration's six frozen files" (p. 10; README): RESULT.md and rvv1_forecast.out are outputs, not frozen
  criteria; say "six pre-registration files". The statistic's lookup tables (`rvv1_range_table.json`,
  `rvv1_drop_table.json`) are not archived; they are regenerable from fixed seeds in `rvv1_lib.py`, which could be said.
- N5. Section 5 limits (p. 7): "(0.18 against 0.78)": say "observed 0.18 against modelled 0.78".
- N6. Kit README (not deposited) uses "breakthrough" ("No breakthrough"); harmless outside the archive, but the house list
  forbids the word anywhere.
- N7. Kit README: "2026-12-05 15:43:34" is the pin's commit date; the pin reached origin at 15:44:53. Say "the pin's
  commit date".
- N8. The kit's own commits are on the local branch, which has diverged from origin/main (merge base 2207a1df48;
  origin/main 3146531d75). The pin is public; nothing in the deposit depends on the kit commits, but the publish gate's
  "decision file after the kit's last commit" will be checked on that local branch.
- N9. Section 2 is called "blind"; DR4TIA1 D1 discloses one P-C smoke-test sky (veto share 0.308) seen before the blind
  run. Fold into S3.

---

## Item 1: numbers verified against their sources (opened directly, not through the kit's audit)

All agree with their sources unless marked. Recomputed figures in brackets.

Registered reading (outcome_map_dr4.out lines 3-13): 1.1375, fit 0.0475, total 0.0629; 1.1575, 0.0487, 0.0572;
+2.19 [0.1375/0.0629 = 2.186], +2.75 [0.1575/0.0572 = 2.753]; UNDECIDED x 2; 7,416 pairs. DR4CS1: 13,111 pairs, 1.0525 /
1.0450, 1.7-2.3 sigma below (-1.66, -2.11 / -2.29); "about 2 sigma above" (N2).
DR4TIA1: 0.9930 +- 0.0072 (sd 0.0407), 0.9923 +- 0.0072 (sd 0.0405); largest 1.060 / 1.050; TB 1.109 +- 0.010, 1.111 +-
0.005; all ten population means and sds in the table; fractions 12/15/20/40/51 % and masses 0.049-0.221; 1.020-1.039;
shortfall 0.10-0.14 [0.100-0.136]; 1.6-2.4 total sigma [1.59-2.38]; 0-3 % of skies; 1,103 / 11,060, sf 0.79 [0.0997];
43 % / 58 % against 19 %; passing 24-31 % [0.243-0.308]; chi2 9.7 / 6.3 / 16.3, limit 14.37; light / heavy +0.077 / +0.012,
z -5.9 to -19; RUWE thirds +0.108 / +0.015 / +0.024, z -1.8 to -11; kappa 0.993 / 0.987 and 1.050 / 1.063 / 1.032 / 1.122 /
1.169; "0.12-0.18 above" [0.129-0.182]; window 0.95-1.05.
DR4TS1: 23,308 pairs; T1 +0.0547 +- 0.0243, C +0.048, boost -0.012 to -0.002, z +0.28, +2.29 to +2.68; T2 +0.0173 +-
0.0174, C +0.063, z -2.60, boost -0.005 to +0.004; T4 +0.0870 +- 0.0101, +0.084, -0.004 to +0.002, 8.32-8.84; T5 240 /
8,169, +0.4308 +- 0.0855, +0.396, -0.033 to +0.002, 4.97-5.33; 2,355 of 2,586; 615 / 240 / 180, factor about 7
[(615-180)/(240-180) = 7.25]; +0.136 +- 0.018 vs +0.039, 5.3 sigma [5.4]; +0.049 / +0.050 / +0.072; 0.2 crossings; chart 2
ranges (LO-HI 0.027-0.053, 0.047-0.103, 0.040-0.195, 0.324-0.421).
DR4TS2 / DR4TS3: E 1.566 +- 0.010, 10.7 % [1.5663/1.4142 = 1.1076]; C 1.520, TP6 1.451, BLc 1.526, BLa 1.555; NO WORD for E;
measured laws 1.575-1.581 (**note says 1.566-1.581**, S2); 4.7-5.3 sigma; 11-13 sigma; BLa 1.2 sigma and 2.3-2.6 sigma; K
+0.0125 and -0.003 to -0.012; alpha 1.371 +- 0.073; D_E 0.057-0.062 (+-0.020), C -0.041 to -0.050, boosts -0.007 to
+0.016, 0.5-1.0 sigma from C, 2.8-3.7 sigma from boosts (ts3_data.out z_B -2.76 to -3.74); 3.3-4.7 sigma; 9-14 sigma;
48 words, 2-3 by chance [48 x 0.0455 = 2.2].
DR4RW1: 10.3 % / 15.9 % (2,186,259 / 21,299,840; 797,180 / 5,013,512); 16.5 % / 7.8 %; 68 % / 6.9 %; >= 41 %; 34.1 % /
7.6 %; 100 % / 11.2 %; 3,178 / 13,141 / 2,071 (DR4TIA1 veto table); all nine blend-table rows (n, purity, three
excesses with errors); core 0.993-1.005, proxy +0.008-0.020 at G 12-15.5, width 0.024-0.036 within 0.005; 12-29 % vs
4-17 %; 5 of 38, up to 0.10; 55 % of 128; scatter 0.003 vs tolerance 0.002; 0.18 vs 0.78; ipd under-predicted 2-3x.
DR4FM1: chi2 816 / 32; 36 % vs 2 %; A -3 to -4 sigma-bar; 0.78 / 0.47; NO WORD x 2. DR4PG3: 6-20 % low; 1.060 / 1.052;
1.027 / 1.019; 0.915 / 0.947, 0.907 / 0.914; NO WORD x 2.
DR4RVV1: >= 5 transits over >= 2.0 yr; p < 0.01; 4 sigma; 99.5th percentile; C2 <= 0.25; C3 30 stars; 0.62 of P-DR4
skies; caught 0.87 / 0.42 / 0.11 / <= 0.02; 10^3.5 d; G_RVS 14; 3,158 QUIET; 1.039 / 1.042 vs 1.145 / 1.170; S 1.90 /
2.82 [(1.1453-1.0394)/0.0559 = 1.894; (1.1696-1.0419)/0.0453 = 2.819]; 3,512 / 1,589 [3,499 / 1,588]; 22,000 / 10,000
[21,870 / 9,928]; 3,772; 1.53 vs 1.25 Msun; 12 / 23 / 40; 1.5 / 1 / 0.67; 3,361; chart 4 means and sds (c4_forecast.csv
against rvv1_forecast.out lines 33-53).
Commit hashes and dates: e878d18e8e, 41e5f89d49, 463675b24c, 6e72b99819, b559b5a1bd, 54aa01939b, 97dfe461ba, 12a9e52244,
0d0187a313, 9813359093 all resolve to the commits described and are ancestors of origin/main and of the pin;
ac219a7d95 and 06e56132ce resolve only locally and carry the same FROZEN_CRITERIA.md (19e5718ab3) and rvv1_score.py
(b9cece4381) blobs as their public replays; 463675b24c changes only the docstring.
DOIs: 24863666 (GEX1_record.json, "The Question Is gamma ..."), 24808043 (DR4FIRST1_record.json, "Gaia DR4: first
measurements, registered and post hoc"), 24798824 (DR4XA1_record.json and publish log, "What Carries the Gaia DR4
Wide-Binary Excess? ..."), 24848142 (WBD1_record.json, "Gaia DR4 Wide Binaries: at Matched Acceleration ..."), 24763220
(DR4RES1_record_v2_0.json, results v2.0). All found; titles match.

## Item 2: prerequisites of the pre-registration claim

The timeline is the table in M2. Archive: the six `prereg/` files in the kit and inside the zip have git blobs equal to the
pin's, origin/main's and HEAD's (FROZEN_CRITERIA 19e5718a, DEPARTURES e9d7fc01, RESULT 9ff29948, rvv1_score 2bdec70c,
rvv1_lib 09968a56, rvv1_forecast.out cec5f91d), matching `data/prereg_manifest.json`.

## Item 4: dates

"5 December 2026", "all run on 5 December 2026": true for every lane by commit date (07:33-15:25 UTC-5). "Day three": M1.

## Item 5: balance and forbidden words

No forbidden word in the TeX, PDF text, metadata, reader README, chart scripts or CSVs (grep). Every section header carries
its status; both readings appear in every section. Imbalances: S1 (the veto's power stated against one companion
population only), S3 (the frozen-rule population that reaches the registered value is not named as such), S6 (a caveat
dropped from the boost side), S10 (what the author's own theory predicts). Generalisation from the extract to "DR4": M3,
S5. Practical advice: M3.

## Item 6: what a critical outside astronomer would attack first

- Section 1: the 250-500 pc shell reads lower (1.05) than 250 pc (1.14) while the related WBD1 record's title says the excess
  is larger at 250-500 pc at matched acceleration; one sentence reconciling the two statistics would pre-empt it. Not said.
- Section 2: the populations are not from DR4 orbits (said); the veto-share comparison is coarse and partly not like for like
  (not said, S3); the frozen-rule population reaches the registered value (not said, S3).
- Section 3: differences cancel a boost by construction (said); T1 and T5 were already seen (not said, S4); T2's flag is
  mostly ipd, which the partner triggers (said).
- Section 4: the eccentricity law is measured on the same pairs (said); the central law's known answer failed (not said, S2);
  D_E is post hoc (said).
- Section 5: "missing RUWE and ipd = 0 are DR4's documented behaviour for non-AGIS astrometry; use all_source_astrometry"
  (not said; M3); the 250 pc label is a parallax cut (S5).
- Section 6: two nulls with no data run (said clearly).
- Section 7: the veto cannot see the long-period companions that move gamma-hat (said); the separation is against one
  provisional population (S1); the central transit count is an unverified relay (said); the fetch approval preceded the
  freeze (M2).

## Item 7: charts

All four PNGs opened. Axes labelled (dimensionless quantities; chart 3 angle in arcsec, log scale); legends complete; no
clipped or overlapping text; footings distinguished by marker shape (circle / square) as well as colour, and chart 3 by
marker and line style, so they survive greyscale. Captions match the CSVs (chart 1 c1_injection.csv, chart 2
c2_fingerprints.csv, chart 3 c3_blend.csv = the blend table, chart 4 c4_forecast.csv / c4_separation.csv). Chart 4 itself
shows P-HI overlapping H_B, which the text should say (S1).

## Item 8: Zenodo description and metadata

Every number in the description matches the PDF. Title (M1), creators and affiliation (identical to GEX1's), licence
cc-by-4.0, version 1.0, new standalone record: as GEX1. Missing related identifier: S7. Description item (4): M3, S5; item
(6): S1. No home path, e-mail address, account name or repository address in the kit's committed files, the PDF text or
the 27 unzipped archive members (grep; the only hit is the Git LFS spec URL inside `WBN1_publish.py`, not archived).

## Item 9: reproducibility claims (README_FOR_READERS)

Checked from the unzipped archive alone: `python3 -I -B wbn1_charts.py` regenerates all eight chart files byte-identical
to the archived ones. `git hash-object` on each `prereg/` file reproduces the manifest's blob. The README correctly says
`wbn1_sources.py`, `wbn1_build.py`, `wbn1_audit.py` need the repository (and TeX), and that the scorer imports other files.
Missing: the guard consequence in S9; the related record list should add the concept DOI (N3).

## Item 10: the kit's audit

Re-run: `python3 -B wbn1_audit.py` -> AUDIT: PASS (10 of 10); `--twin` -> 12 of 12 twins bite; both outputs byte-identical
to the committed ones. The audit would catch none of the three MUST FIX items:
- M1: no check of day counting. Proposed A11: derive the day number from the release date (2026-12-02 = day one, as in
  DR4LIT3 / DR4LIT4) and the note's date, and require the title's word to equal it.
- M2: A10 checks only that quoted commits are ancestors of the pin with the quoted times. Proposed A12: for every "came
  after" / "before" sentence, a fact pair (earlier, later) checked with `git merge-base --is-ancestor earlier later`; and a
  sweep that lists every `OWNER_DECISION_*` file at the pin whose text names the epoch-RV fetch (grep "epoch-RV" /
  "EPOCH_PARAMETERS_RVS"), failing if any such decision precedes the criteria commit and is not named in section 7; and a
  check that printed times of replayed commits are labelled as carried-over dates when a commit's recorded date is earlier
  than its parent's.
- M3: no scope check. Proposed A13: facts carry a `scope` field (extract / sample / DR4 documentation); a sentence that
  prints an extract-scoped fact must contain "extract" (or the sample's name) and must not begin "In DR4"; and the
  sources step greps the record's DR4 data-model quotations (DR4WBA AUDIT R1) for every column the note gives advice on
  (ruwe, ipd_frac_multi_peak) and fails if the note states a different cause.
- S7: extend A7 to require every DOI printed in the PDF among `related_identifiers`.

## Judgment

The kit is careful work: every number I checked (over 150 individual values) agrees with its source line, the arithmetic
recomputes, the archive is reproducible and the verbatim pre-registration files are byte-identical to the pin. It is not
fit to deposit as it stands. The title's day count contradicts the record's own dated usage; section 7 states an order of
the owner's fetch decision that git does not show (the fetch was approved before the freeze; only the run-order decision
came after, and D5 sits after it on the public branch), in the very paragraph that carries the pre-registration claim; and
section 5's headline advice to working astronomers gives an extract artefact as the cause of behaviour that DR4's own data
model, already quoted in the record on release day, prescribes. Once M1-M3 are fixed, and preferably S1-S3 (power stated
against one population only, the central law's failed check, the frozen-rule population), the note is a fair,
balanced and well-sourced information-only record and fit to deposit.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

---

## SECOND LOOK (the DR4TIA2 revision)

Reviewed: kit commits 58c3a8c630, 4a3de6ec4a, 402da8e8fb, 9f99ce2a84; PDF `WBN1_dr4_wide_binaries_three_days_after_release_2026.pdf`
(11 pages, every page read), its TeX, `WBN1_zenodo_metadata.json`, README_FOR_READERS.md, README.md; pin c3d3b37961 (public;
every commit the note names is its ancestor). DR4TIA2's RESULT.md, FROZEN_CRITERIA.md, `tia2v_checks.out` / `.json`,
`tia2v_post.out`, `tia2v_lib.py` and DR4TIA1's `tia1_lib.py` opened directly. REVIEW_RESPONSE.md not used as evidence.

**Counts for this second look: 1 MUST FIX, 3 SHOULD FIX, 5 NOTE.**

### 1. Were the first review's items applied? (read from the PDF)

All three MUST FIX and all ten SHOULD FIX are applied as written: M1 title "three days after release" (PDF, metadata,
both READMEs); M2 section 8 "When it was fixed, and in what order" names ab41d47cde first, 0d0187a313 as the run-order
decision after the scorer, D5 and the header after it, 3146531d75 as the first fetch code, and labels carried-over dates;
M3 section 6 scoped to the extracts with DR4's data-model text and the AGIS RUWE pointer, the old cause gone (erratum
4faabfa34e is an ancestor of the pin); S1-S10 present (S7: 24763220 is now a related identifier; S10 says "standard
gravity" where the verdict page says "LCDM", an acceptable paraphrase). The first review's N1, N2, N4, N5 and N9 are
applied. One application introduced an error: README_FOR_READERS line 34 still says "Sections 2 to 6 of the note are post
hoc"; after renumbering, sections 2 to 7 are (SF2).

### 2. The new section 3 against DR4TIA2's own files

Agree with the files: candidates reproduce 13,141; mass range 13,131; halves 6,650 / 6,481 (sum 13,131); 16,000 mocks in
three rounds; chi2_min 138(.1); ESS 7.3; lgain 0.480 at the 0.5 wall; sf about 1.8 (posterior 1.79); all nine held-out
misses (real, predicted, z): pair_astro_after_ipd 0.041 / 0.000 / +8.2(3), astro_G0 0.176 / 0.061 / +6.1, miss_G0 0.132 /
0.049 / +5.7, R75 0.100 / 0.053 / +4.4, t2.5_G0 / G1 0.029 / 0.044, 0.011 / 0.019, +4.1 / +3.8, S3 / S5 0.092 / 0.061,
0.132 / 0.086, -4.0 / -3.7, t1.15_G0 0.069 / 0.101 / -3.5; twin DF worst S3 -12.65; KA1 ESS 1.6, KA2 ESS 2.7; period
ranges log P 1.5-4.5 (10^1.5 d = 32 d, 10^4.5 d = 87 yr), 2.0-5.0 (0.27-274 yr), 4.5-6.0 (87-2,740 yr), 0.15-1 arcsec;
13 cells; 615 against 240. The lane's word is quoted exactly ("NO WORD (THE DETECTOR MODEL DOES NOT FIT)"), and the
section says plainly "no sky was drawn and no gamma-hat was formed". No fitted value is presented as a measured property:
sf about 1.8 is printed once as "a misfitting model's preferences, not a measured population", with no parameter table
(the "Two readings" paragraph reuses the pull toward many companions as the lane does, with the lane's counter-sentence).

**MUST FIX W1. The counts "25 shares", "18 degrees of freedom", "9 of 29" and "20 of 29" are wrong in the lane, and the
note copies them.** `tia2v_lib.py` lines 42 and 351-353 define the fitted shares as OBS_NAMES = miss_G0-2, t1.15 / t1.4 /
t2.5 x G0-2, ipd2_G0-2, astro_G0-2, S3, S5, R35, R75: **22** shares (FROZEN_CRITERIA.md section 1 lists exactly these 22
names and calls them "the 25 fitted shares"). Plus 4 flow numbers, the held-out check covers **26** quantities:
`tia2v_checks.json` `names` has 26 entries, `ppc.z` has 26 values of which 9 exceed 3, `df.z` has 26 of which 20 exceed 3.
`tia2v_post.out` line 2 prints "for 25 shares, 7 parameters (dof 18)" from a hard-coded string (`tia2v_post.py` line 70);
the true count is 22 - 7 = **15**. `tia2v_checks.py` line 95 hard-codes "of 29". The word does not change (chi2 138 for 15
dof is worse, and 9 misses remain), but four printed numbers are false.
Correction: in the abstract item (2), section 3 (tex line 169 and the fit and check paragraphs), the "Its limits" twin
sentence, the Zenodo description item (2) and README_FOR_READERS: "22 shares", "chi2_min = 138 for 15 degrees of freedom",
"9 of 26 shares and flow numbers beyond 3 sigma", "20 of 26"; add once: "(the lane's files print 25, 29 and 18 degrees of
freedom; its own share list and check output hold 22 shares and 26 checked quantities)". Change the facts so that the
audit reads the counts from `tia2v_checks.json` (`len(names)`, the count of |z| > 3) instead of from the lane's text.

**SHOULD FIX SF3. "Of 13 cells that no calibrated observable sees" (tex line 209), "seen by no calibrated observable"
(tex line 220, description item 2).** The lane's definition is cells "where every counted signal sees fewer than 20 % of
companions" (RESULT.md line 74). Write "13 cells in which every counted observable sees fewer than 20 % of companions".
NOTE: "resolved companions (log P >= 6.0) are removed by the selection" omits the lane's "with G2 < 20".

### 3. The softening: "the same detector model"

What the code shows. DR4TIA1 (`tia1_lib.py` lines 186-187, 264-283, 365-383): RUWE = sqrt(ruwe0(G)^2 + excess) with the H4
proxy core `ruwe0`; NSS listing = excess > D_N_any_table (0.0575, any NSS table); H4's ipd geometry rule; resolved and
triple rules; an RV model; no missing RUWE ("the model has no missing RUWE", D2). DR4TIA2 (`tia2v_lib.py` lines 151, 530,
573; FROZEN_CRITERIA section 2; D1): the same orbit arithmetic and H4 orbit-to-RUWE response (excess with H4's sig_eff and
c_R), but DR4RW1's measured core by G, colour and ecliptic latitude and its blend draw; astrometric listing = 10^lgain x
excess > D_N (0.182, the astrometric threshold, not the any-table one) x 10^lDN; missing RUWE modelled by the data model's
replacement; eps_ipd on the ipd rule; no RV or triple observable. RESULT.md line 157: "The detector inherits DR4RW1's
stated failures and H4's orbit-to-RUWE response".

So "the same detector model" overstates it. What is shared is H4's orbit-to-RUWE response and the rule that a star is
listed only when its RUWE excess crosses a threshold. DR4TIA2's version is the more flexible one: it has a better core,
missing RUWE and three free detector nuisances. Its failing shares (bright-star listing, listed stars at RUWE < 1.4) are
the ones that rule governs, so the inference carries over to DR4TIA1 a fortiori for the shared part. It is not a test of
DR4TIA1's exact settings.

**SHOULD FIX SF1.** Replace tex lines 155-159 with:
> The populations were run through the record's detector model. Lane DR4TIA2 (section 3) built a more flexible version of it.
> It keeps the same orbit-to-RUWE response and the same rule that a star is listed as a binary only when its RUWE excess
> crosses a threshold. It adds DR4RW1's measured single-star core, missing RUWE as DR4's data model prescribes, and free
> RUWE gain, listing threshold and ipd efficiency. Even so, no population reproduced DR4's pair-velocity-free observables:
> DR4 lists binaries that keep single-star astrometry, and it lists far more bright binaries than the model can make (0.176
> against 0.061). The shortfall of 1.6-2.4 sigma and the veto-count words rest on that shared response and listing rule
> (and on a cruder core with no missing RUWE). The known answers have no companions and do not depend on them: Newtonian
> skies read near 1, and a planted boost is read back.

In section 3, tex line 169: "with the detector model of section 2" -> "with section 2's orbit-to-RUWE response and listing
rule, DR4RW1's core and blend, the data model's missing RUWE and three free detector nuisances (gain, listing threshold,
ipd efficiency; D1)". Section 3 "Its limits": add "and H4's orbit-to-RUWE response" after "DR4RW1's stated failures". In the
abstract item (1), section 9 and description item (1): "the detector model behind these populations" -> "the orbit-to-RUWE
response and threshold listing rule behind these populations". The same change goes in README_FOR_READERS line 38.

Known answers: correct as stated. P-0 and the planted boost carry no companions, so the companion detector terms
(excess, listing, ipd, triple) are zero. DR4TIA1's P-0 veto row is 0 at RUWE, ipd, NSS and triple. "Do not depend on its
companion terms" is the precise form.

### 4. Abstract, section 9, Zenodo description

Every number in the abstract and description matches the body, apart from W1's counts (25, 29). Both readings remain at
equal strength. In section 9 the parenthesis "(in a detector model that, section 3 shows, does not fit DR4)" is attached to
the boost reading only. Section 2's text now says the veto-count words, which bear on the companion side, rest on it too
(NOTE: put the parenthesis after "Neither reading reproduces every statistic", or repeat it on the companion side). No
forbidden word: the grep hits are "approved" and "closest", which are false positives.

### 5. Renumbering

The PDF cross-references are all correct: sections 2-7 are post hoc, section 8 is the pre-registration, "P-DR4 of section
2", "section 6" for RUWE, "section 3" for DR4TIA2, and charts 1-4 sit in sections 2, 4, 6 and 8. The kit README maps the
charts correctly. Error: README_FOR_READERS line 34 "Sections 2 to 6" (**SHOULD FIX SF2**: "Sections 2 to 7"). NOTE: audit
check A7's label still says "the four DOIs", while the metadata holds five (A14 checks them).

### 6. Audit re-run

`python3 -B wbn1_audit.py` gives AUDIT: PASS (16 of 16). `--twin` bites 23 of 23. Both committed outputs are unchanged by
the re-run. Neither catches W1, because the audit checks the note's text against the lane's text and the lane's text is
wrong. The proposed fix is in W1.

### Judgment (second look)

The note is not fit to deposit as it stands: W1 puts four false counts (25 shares, 18 dof, 9 of 29, 20 of 29) into the
abstract, body and description. Once W1 is fixed, and SF1 replaces "the same detector model" with the shared-response
wording, it is fit to deposit.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
