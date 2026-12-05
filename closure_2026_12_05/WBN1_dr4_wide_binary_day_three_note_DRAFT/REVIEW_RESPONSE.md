# WBN1 response to the independent review (REVIEW_INDEPENDENT.md, 14d42feb21)

The fixes are in 58c3a8c630 (fixes and rebuild). This file and the refusal test's re-run are committed after it. I checked
each item at its cited source before applying it. Every new number comes from `wbn1_sources.py` (path:line at the pinned
commit) and enters the TeX through a generated macro. The coordinator's decisions on each item were followed.

The pin moved from 9813359093 to `4faabfa34e` (origin/main at the revision). It moved so that the DR4RW1 erratum
(4faabfa34e) and the first commit of the epoch-RV fetch code (3146531d75) are ancestors of the pin. Every earlier fact was
re-read at the new pin and still matches; the six pre-registration blobs are unchanged.

Totals: 22 items (3 MUST FIX, 10 SHOULD FIX, 9 NOTE). 20 were applied (2 of them as the coordinator's decision reworded
them: M1's section title, S9's wording) and 2 were not applied (N8 and N9, with reasons below). Part of M2 and part of S10
were left out because no committed file holds them (below). All four proposed audit checks were added, each with a twin.

## MUST FIX

| # | status | what was done, and where |
|---|---|---|
| M1 | applied | Title: "Gaia DR4 wide binaries, three days after release: an injection audit, companion fingerprints, what a missing RUWE means, and a pre-registered epoch-RV veto". Changed in the TeX, the metadata, both READMEs, the publish script and its refusal test. The PDF and TeX were renamed to `WBN1_dr4_wide_binaries_three_days_after_release_2026.*`; the kit folder keeps its name (the kit README says so). New check A11 derives the day count from the release date (outcome map "DR4 2026-12-02") and the note's date, using the record's own usage (DR4LIT4 "day three" scanned 2026-12-04). Twin T13 restores the old title and bites. |
| M2 | applied | Section 7, "When it was fixed, and in what order", now gives the order from git: the GO (ab41d47cde, 14:56:18) and its correction (c65bbedea6, 14:59:14) came before the criteria (e878d18e8e, 15:01:23). Then D1 to D4, the forecast, the scorer (41e5f89d49, 15:19:48) and the result (77cfaa3f9e). Then "RV first" (0d0187a313, 15:28:17), which orders that raw files land unread. D5 and the scorer header (463675b24c) sit after it on the public branch, and the fetch code's first commit (3146531d75) is at 16:08:44. In bold: "The approval to fetch therefore preceded the criteria by five minutes." The note states what the pre-registration rests on: no epoch RV had been fetched or read when the criteria, the departures and the scorer were committed. It also states that printed times are recorded dates and that replayed commits keep their originals' dates. The departures paragraph ("All times are the commits' recorded dates ...") and the abstract (approval first) were fixed the same way. Facts added: `git.go`, `git.corr`, `git.fetchcode`, `go.posthoc`, `corr.freeze`, and an ORDER list checked by ancestry in the sources script and by A12. **Not applied:** the fetch's start time (21:08:57 UTC) is in no committed file at the pin (`git grep "21:08:57"` finds nothing), so it is left out. |
| M3 | applied | Section 5 is retitled "What a missing RUWE means" (the coordinator's title, not the reviewer's). It now opens with the two extract definitions (inner: parallax > 3.5 mas, parallax_over_error > 5, parallax_error < 2 mas, \|b\| > 10 deg; shell: parallax > 1.75 mas) and says the section is a measurement on those extracts plus a pointer to the data model, not a finding about DR4. A paragraph "What the data model says" quotes DM-gs `ruwe` and `ipd_frac_multi_peak` as DR4WBA AUDIT.md (lines 73-86) quotes them, names all_source_astrometry's AGIS ruwe, and cites the erratum (4faabfa34e). The ipd zero is now given as the data model's value for non-AGIS astrometry; the extract's lack of a null marker appears only in a parenthesis. The practical advice follows the coordinator's wording, and the "check how your extract stores nulls" advice is gone. Abstract item (4), the Zenodo description and the reader's README were changed to match. DR4WBA does not mark these quotations PROVISIONAL, so none is added. New check A13; twins T17 (an extract number stated as "In DR4") and T18 (the old cause restored) bite. |

## SHOULD FIX

| # | status | what was done, and where |
|---|---|---|
| S1 | applied | The abstract, section 7, section 8, the description and the reader's README now say the separation is against DR4-rate companions (S = 1.90 / 2.82; about 2.0 / 3.0 at the archive's ceiling). Section 7 adds the central population (1.69 / 2.05) and the high corner (0.32 / 0.49: no power, as chart 4 shows). "At best" is removed. |
| S2 | applied | Section 4: "Under the measured laws the edge reads 1.5751 to 1.5812 (thermal 1.5663)". Under the central law the Newtonian known answer failed (1.4095 ± 0.0013 against √2), so every E word under that law is NO WORD. The abstract and the description carry the same caveat. |
| S3 | applied | Section 2 now says T2 is the population the frozen rule would have called P-DR4 (sf 2.01) and that it reaches the registered value, while departure D2 re-targeted P-DR4 (sf 0.79). It quotes the lane's "a coarse factor-2 band" and "not like for like" for the veto check behind both NO WORDs, and notes the smoke-test sky of P-C (veto share 0.308) seen before the blind run (N9 folded in here). |
| S4 | applied | Section 3: T1 matches DR4HC1 H1 (+0.054 ± 0.022) and T5 extends DR4PMA1 (+3.02 σ), both on the same velocities. The description says so in one clause. |
| S5 | applied | The scope words are in section 5, the abstract, the description and the reader's README: the extract definitions, and "nearest other extract star ... on 6,218,933 extract stars with G < 17 and \|b\| > 14.5; neighbours outside the extract are not counted". Chart 3's title now says "in the DR4 extract". A13 enforces the word "extract" wherever an extract-measured number is printed. |
| S6 | applied | Section 5, "Two readings": the lane's caveat is restored (cut C4, parallax consistency, removes companions that disturb the parallax; the lane did not separate that part). |
| S7 | applied | 10.5281/zenodo.24763220 is added to `related_identifiers` (relation "references", as GEX1's) and to the publish script's checked RELATED list. New check A14 requires every DOI printed in the PDF to be a related identifier; twin T19 bites. |
| S8 | applied | Section 7 header: "[PRE-REGISTERED (no epoch-RV value read)]". The audit's status list was updated to match. |
| S9 | applied (coordinator's wording) | Section 7 and the reader's README: the scorer's guard names ac219a7d95; an outside reader must point it at the public e878d18e8e; the manifest's blob hashes show the files are the same. The archived files are not edited. |
| S10 | applied | Section 1: "The record's verdict page gives the project's currently adopted form ('form B') and standard gravity both predicting 1.000 for these pairs, so a reading of 1 is what both give; the registered boost templates are those of the unscreened law." Source: verdict page line 31. **Left out:** the coordinator's phrase "(they are inside its screening length)", because the cited line does not say it. A5 now allows two theory sentences (the templates' origin and this one) and counts sentences naming "adopted form" or "form B". |

## NOTE

| # | status | what was done |
|---|---|---|
| N1 | applied | "at most 3,772 have both stars at G_RVS ≤ 14, where DR4 computes epoch RVs" (DR4RVV1 DEPARTURES D3). |
| N2 | applied | "+1.63 to +2.00 σ above that shell's own Newton reference" (DR4CS1 table). |
| N3 | applied | The reader's README gives the concept DOI 10.5281/zenodo.24760340 beside the version DOI. The PDF keeps the version DOI only. |
| N4 | applied | "six pre-registration files" (criteria, departures, result, scorer, library, forecast output) everywhere. The note and the reader's README say the lookup tables are regenerated from the library's fixed seeds (e.g. 20261205800). |
| N5 | applied | "(observed 0.18 against modelled 0.78)". |
| N6 | applied | "breakthrough" removed from the kit README. |
| N7 | applied | The kit README says "the pin's commit date". |
| N8 | not applied (no change needed) | The kit's commits are on the local branch, which differs from origin/main; nothing is pushed by this session. The publish gate's "decision after the kit's last commit" is checked on the branch where the decision is committed. The kit README already says the owner commits the decision file after the kit's last commit. |
| N9 | not applied separately | Folded into S3 (smoke-test sky stated in section 2). |

## The reviewer's proposed audit checks: all added, each with a twin that bites

- **A11** checks the day count in the title against the release date and the record's day-one usage (twin T13).
- **A12** checks four things (twins T14, T15, T16):
  - every stated (earlier, later) pair is an ancestry at the pin;
  - every `OWNER_DECISION_*` file at the pin that names the epoch-RV fetch (three files) is named in the PDF by the commit that added it;
  - the approval-first sentence is present;
  - the "replayed commits keep their originals' dates" statement is present, because D1 and D5 have recorded dates earlier than their parents'.
- **A13** checks that extract-measured facts (a `scope` list in facts.json) are printed only in sentences that say "extract" and never "In DR4", that the data-model cause is given, and that the old extract-artefact cause is absent (twins T17, T18).
- **A14** checks that every DOI in the PDF is in the metadata (twin T19). A7 now requires the five related DOIs.

Results: audit PASS 14 of 14; 19 of 19 twins bite. The PDF has 10 pages; the body font went to 10 pt to stay within 10 pages after the
additions. A second build gives the same PDF and archive bytes. The A6 check name no longer prints a file count, so the
audit output does not change when files are added to the folder.

## Item 6 of the review, not in the numbered list

The reviewer suggests one sentence reconciling the 250-500 pc shell's lower γ with WBD1's larger matched-acceleration
excess there. Not added: no coordinator decision covers it, and the sentence would need numbers this note does not yet
source. GEX1 already states it ("in γ the registered repeat at 250-500 pc read lower").

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Revision for DR4TIA2 (the owner's "Hold for DR4TIA2"; the coordinator's instructions of 2026-12-05)

Pin moved to `c3d3b37961` (origin/main with DR4TIA2's result). Every earlier fact re-read and still matching; 338 facts from
34 files and 17 commits. Every new number enters through facts and macros.

| item | status | what was done, and where |
|---|---|---|
| 1. New section | applied | Section 3, "A companion fit without pair velocities: the detector model does not fit [POST HOC (information only)]". It covers the design (the lane's frozen title, quoted); the velocity-free audit and its two planted twins; the rebuild (13,141 reproduced, 13,131 after the mass range, halves 6,650 and 6,481); the 25 shares; and the fit (16,000 mocks, chi-square 138 for 18 degrees of freedom, effective sample size 7.3, one nuisance at its prior wall). One sentence says the fit pulls toward many companions (fraction scale about 1.8) and calls these "a misfitting model's preferences, not a measured population". No parameter table is printed. The held-out check (9 of 29 beyond 3 sigma) is a table of the real, predicted and z values of the lane's list. The section also gives the lane's diagnosis (the listing threshold; binaries that keep single-star astrometry; bright-star listing), the motion-change echo of DR4TS1's 615 against 240, the word on both footings NO WORD (THE DETECTOR MODEL DOES NOT FIT), and that no sky was drawn and no gamma-hat formed. It then covers which observable sees which period range, with the unseen velocity-relevant range (about 90 to 2,700 yr, 0.15 to 1 arcsec), the known answers at effective sample sizes 1.6 and 2.7, the doubled-fraction twin (20 of 29, worst z -12.7), and both readings with the lane's own "against" sentences. A table instead of a chart: the lane's z already folds the model floor into its error, so a band drawn from the printed predicted sd would mislead. |
| 2. Section 2 softened | applied | Section 2's limits say the populations ran through the detector model that DR4TIA2 found does not reproduce DR4's pair-velocity-free observables (threshold listing; binaries with single-star astrometry; 0.176 against 0.061 bright listing), that the 1.6 to 2.4 sigma shortfall and the veto-count words rest on that model, and that the known answers do not. The abstract item (1) and the Zenodo description carry the sentence "the detector model behind these populations was later found not to fit DR4's pair-velocity-free observables", with the known-answer clause. Section 9's "Two readings" adds the same qualifier to the 1.6 to 2.4 sigma gap. |
| 3. Sections 7 (was 6) and 9 (was 8) | applied | The per-pair section is unchanged apart from its number. Section 9's list gains DR4's own detection function for binaries: the non-single-star tables' orbital and acceleration columns, and the single-star RUWE kept in all_source_astrometry for replaced stars, none of them on the project's disk. The label stays UNDECIDED on both footings. |
| 4. Title | applied | The subtitle now lists the contents: "..., an injection audit, a companion fit without pair velocities, companion fingerprints, what a missing RUWE means, and a pre-registered epoch-RV veto". Metadata and both READMEs updated. The publish script's short title ("three days after release") and the refusal test needed no change. 11 pages at 10 pt; the build and audit now allow 8 to 11 pages. No trimming was needed. |
| 5. Audit | applied | New facts for section 3. A15: the abstract and the description both carry the softening sentence (twins T20, T21). A16: a DR4TIA2 fitted parameter (`param_keys` in facts.json) may be printed only in a sentence that calls it a misfitting model's preferences, and no parameter-table word (posterior mean, muP, sdP, lgain, lDN, eps_ipd) may appear (twins T22, T23). A5 now expects 9 numbered sections. |
| 6. Rebuild and checks | applied | Rebuilt, re-run and committed in two steps; the refusal test was re-run from the content commit. |

## Second look (REVIEW_INDEPENDENT.md, SECOND LOOK, commit 0447333833)

The pin moved to `d3d6d257aa` (origin/main with DR4TIA2's erratum). Every earlier fact was re-read and still matches: 348
facts from 35 files and 18 commits. Totals: 9 items (1 MUST FIX, 3 SHOULD FIX, 5 NOTE). 8 were applied with the
reviewer's or the coordinator's wording; 1 needed no change (N5).

| # | status | what was done, and where |
|---|---|---|
| W1 | applied | DR4TIA2's counts are now computed by `wbn1_sources.py` from the lane's own files, not from its printed text: 22 shares (`len(names)` of `tia2v_checks.json` minus the 4 `pair_` flow numbers), 26 checked quantities (`len(names)`), 9 held-out and 20 twin values beyond 3 sigma (counts of \|z\| > 3 in `ppc.z` and `df.z`), 7 parameters (rows of RESULT.md's parameter table), 15 degrees of freedom (22 − 7). Corrected in the abstract item (2), section 3 (what was done, the fit "138 for 15 degrees of freedom (22 shares, 7 parameters)", the check "9 of 26 shares and flow numbers", the twin "20 of 26"), the Zenodo description item (2) and README_FOR_READERS. Section 3 now says once: "The lane's files print 25 shares, 18 degrees of freedom and 29 checked quantities; an erratum beside the lane (d3d6d257aa) gives the counts used here, which this note recomputes from the lane's own check output and share list." New audit check A17 recomputes the counts from `tia2v_checks.json` and the parameter table at the pin. It requires the computed facts and the printed macros to equal them, and forbids the misprinted 25 / 18 / 29 outside the erratum sentence. Twins T24 (a planted 29 as the checked count), T25 (the facts' share count set to 25) and T26 ("9 of 29" in the PDF text) all bite. A10 skips the computed facts, which A17 re-does. |
| SF1 | applied | Section 2's paragraph is the reviewer's replacement text, word for word, with its two numbers as macros. Section 3: "with section 2's orbit-to-RUWE response and listing rule, DR4RW1's core and blend, the data model's missing RUWE and three free detector nuisances (gain, listing threshold, ipd efficiency; D1)". Section 3 limits: "... DR4RW1's stated failures and H4's orbit-to-RUWE response". The abstract item (1), the description item (1) and README_FOR_READERS now say "the orbit-to-RUWE response and threshold listing rule behind these populations were later found not to fit DR4's pair-velocity-free observables", with "the known answers carry no companions and do not depend on them". Section 9 has the same qualifier (see the NOTE below). A15 checks the new sentence. Twins T20 and T21 were updated and bite. |
| SF2 | applied | README_FOR_READERS: "Sections 2 to 7 of the note are post hoc". |
| SF3 | applied | Section 3 body: "Of 13 cells in which every counted observable sees fewer than 20 % of companions"; its "Two readings": "lies in cells where every counted observable sees fewer than a fifth of companions"; description item (2): "in cells where every counted observable sees fewer than 20 % of companions"; README_FOR_READERS the same (source: DR4TIA2 RESULT.md, the W_U definition). |
| N1 (resolved companions) | applied | "resolved companions (log P ≥ 6.0, with G2 < 20) are removed by the selection". |
| N2 (section 9 parenthesis) | applied | The qualifier now follows "Neither reading reproduces every statistic", so it covers both readings: "(and both lean on companion models whose orbit-to-RUWE response and threshold listing rule, section 3 shows, do not fit DR4)". It was removed from the boost-only position. |
| N3 (A7 label) | applied | "the five DOIs". |
| N4 (known answers, precise form) | applied | "The known answers have no companions and do not depend on them" (section 2, reviewer's text); "carry no companions and do not depend on them" (abstract, description, README_FOR_READERS). |
| N5 (S10 paraphrase) | no change needed | The reviewer judged "standard gravity" for the verdict page's "LCDM" acceptable. |

Results: 11 pages at 10 pt. Audit PASS 17 of 17; 26 of 26 twins bite. Build reproducible. The refusal test was re-run
from the content commit.
