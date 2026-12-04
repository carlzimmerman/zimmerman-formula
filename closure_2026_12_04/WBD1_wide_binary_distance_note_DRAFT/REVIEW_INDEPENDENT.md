# WBD1 independent review (DRAFT kit, NOT PUBLISHED)

Reviewer: an independent agent session that did not write the kit. Read: the PDF (5 pages) and its TeX and body, README,
FROZEN_CRITERIA, DEPARTURES, facts, sources / build / audit / publish / refusal-test scripts and outputs, the Lean file and
compile ties, the archive and manifest; the three lanes (criteria, results, departures, json / out, and the code
`fa2_lib.py`, `fa2_run.py` outputs, `td1_lib.py`, `td1_run.py`, `td1_twins.out`), DR4PZ1's `pz1_scan.py` (the sky machinery
the lanes import), the builder's `delta_mu_and_sigma`, DR4CS1's FROZEN_CRITERIA (parts), and DR4WBP1 PRIOR_ART.md. No
kit file was edited; nothing was run in the repository; no network; no token. Reviewer recomputations were small read-only
scripts in a scratch directory outside the repository, reading the two sample catalogues and the DR4 extract columns;
they are labelled **[reviewer]** below.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Overall judgement

The numbers are faithful: every number I spot-checked against the lanes' files is right (one caption is wrong, finding 4),
the frozen words are first and verbatim, the footings are paired everywhere, and none of the forbidden verbs occurs in the
note's own prose. The core design is sound: each data pair gets Newtonian mocks at its own observed masses, separation and
distance with the cuts applied, and each sample is compared with its own mocks. My recomputations show that parallax noise,
Lutz-Kelker effects, bin migration and proper-motion noise are too small in DR4 to make the effect (O1). The near-far
difference D_UV (5.7 sigma) is the robust result. It is present in every acceleration bin [reviewer, O2].

The note goes further than its lanes in three places:
1. The nine-slice "profile" and the zero-distance limit are presented as being at fixed acceleration and magnitude. They
   are each slice's own cell mix, and the fainter star's mass doubles across them (finding 3).
2. "No step at 250 pc" is stated flatly. The lane says a step of a few hundredths, about 40 % of D_UV, is not excluded
   (finding 2).
3. Reading (a) cites a companion fraction x1.5 reaching 68 % of D_UV without saying that this population overshoots every
   wide slice by about 0.08 (finding 1).

The companion model's word is honestly NO WORD. But the note gives too little weight to two points: no single population
fits the wide, close and D_UV statistics together; and the close-pool residuals sit exactly where the close pool's own
selection changes most with distance (findings 7, 8). The kit cannot be reproduced from the deposit: no repository is
named, and the archive holds no analysis code (finding 5).

Counts: MUST FIX 6, SHOULD FIX 13, OPTIONAL 10.

## Findings

### MUST FIX

**1. Reading (a)'s "for" column, and Result 2, cite companion variants that raise f without saying they break the wide-level
match.** Places: Section 5 table, reading (a), "the companion fraction x1.5 already gives 68 % of D_UV". Section 3, "the
population's high and low corners, which bracket its uncertain inputs, give 0.63 +- 0.12 (HI) and 0.34 +- 0.07 (LO); only
the companion fraction x1.5 (F_hi) comes within 2 sigma".
- Evidence, `DR4TD1/td1_results.json` MOD, wide level, inverse-variance weighted mean of data minus model over the nine
  slices:

  | population | wide residual | model 0-100 pc | model 450-500 pc | f |
  |---|---|---|---|---|
  | central C | -0.004 | | | 0.44 |
  | F_hi | **-0.082** | +0.088 | +0.210 | 0.68 |
  | HI | **-0.097** | +0.096 | +0.226 | 0.63 |
  | LO | +0.032 | | | 0.34 |

  The data are +0.015 at 0-100 pc and +0.123 at 450-500 pc. `td1_results.out` gives HI's per-slice z from -3.2 to -8.3.
  DR4TD1 RESULT.md itself says "No single population fits all three pools".
- Fix: wherever F_hi or HI is quoted, add that these populations put the wide level about 0.08-0.10 above the data in
  every slice, so a larger fraction does not by itself close the D_UV gap. In reading (a) either drop the F_hi item or
  move it to "against or open" with that clause. Say in Section 3 that the central population matches the wide level,
  LO matches the close level, and none matches wide, close and D_UV together.

**2. "No step at the 250 pc boundary" is stated more strongly than the lane allows.** Places: Summary (1), "with no step at
the 250 pc sample boundary"; metadata description, "without a step at 250 pc".
- Evidence: the step contrast is C = +0.0288 +- 0.0226 (1.27 sigma; 1.18 widened). DR4FA2 RESULT.md, "Two readings":
  "They also cannot exclude a step of a few hundredths beside a trend."
- A step of 0.03 is about 40 % of D_UV (+0.074). A step is exactly what the two un-equalised pipeline differences (R_chance
  field densities; cut 13's neighbour window) would make. So the unexcluded step bears directly on how much of D_UV is a
  distance trend.
- Fix: "with no significant step at 250 pc (step contrast +0.029 +- 0.023); a step of a few hundredths, which the two
  pipeline differences that could not be equalised would make, is not excluded". Make the same change in the metadata.

**3. The nine-slice levels and the zero-distance limit are presented as "at fixed acceleration and absolute magnitude"; they
are not.** Places: the title ("... Rises with Distance ... at Fixed Acceleration"); Summary (1), where the nine-slice
sentence follows "At matched Newtonian acceleration and matched absolute magnitude of the fainter star"; Section 6, "a
profile in nine slices at fixed acceleration"; Section 4, the L1 limit fitted on these levels.
- Evidence: `fa2_results.out` labels every nine-slice and four-slice level "(own cell mix, information)". Only D_UV and
  the slice differences d01, d12, d23, d03 (and the adjacent nine-slice differences) are matched cell by cell. d03 is
  matched on only 22 cells, and D-FA2-01 says the 0-150 and 350-500 pc slices "share few cells with >= 20 pairs".
- **[reviewer]**, wide pool, from the two catalogues:

  | slice | median mass of the fainter star | share below 0.5 Msun | median total mass | median abs(z) |
  |---|---|---|---|---|
  | 0-100 pc | 0.32 Msun | 0.81 | 1.05 Msun | 46 pc |
  | 450-500 pc | 0.72 Msun | 0.00 | 1.76 Msun | 263 pc |

  So the profile runs from an M-dwarf sample to a K/G sample, and the L1 limit is the zero-distance limit of a mixture that
  changes along the fit.
- The model comparisons use the data's weights, so the frozen Q3 words are like-for-like. The plain-language readings are
  not ("nothing at zero distance"; "excess goes from +0.015 to +0.123" at fixed acceleration).
- Fix: say in Section 1 and in the Summary that a slice's level uses that slice's own cells (not matched across slices).
  Name d01 / d12 / d23 / d03 and D_UV as the matched statistics. In Section 4 state that the L1 limit is dominated by M
  dwarfs at the near end. In Section 6 replace "at fixed acceleration" for the nine-slice profile with "each slice against
  its own matched mocks".

**4. Table 1 caption: "mean of 42 skies" is wrong; the model columns are means of 32 skies.**
- Evidence: `td1_run.py` uses `vts = [vts[k] for k in D.CAL["C"]]` with `CAL["C"] = range(32)`. `td1_results.json`
  gives MOD C R = 32. DR4TD1 RESULT.md says "central C (32 skies)", and `td1_twins.out` says "central population, 32
  skies" for the diagnostics.
- The fact `td1.nsky.C` reads 42 (the family total, 32 calibration + 10 twins) from the criteria table
  (`WBD1_sources.py` line 246). The number is copied correctly but means the wrong thing. The audit (A6, A12) cannot see
  this kind of error.
- Fix: read the count from `td1_results.json` MOD C R (32), and print "mean of 32 calibration skies".

**5. The deposit cannot be reproduced: no repository is named, and the archive holds no analysis code.** Places: Section 7,
"commits on the public branch" and "Reproduction. The analyses are in closure_2026_12_04/"; the archive manifest.
- Evidence: the PDF and the metadata name no repository URL; `related_identifiers` holds only the two DOIs. The 37
  archived files are results, criteria and kit files.
- These are not archived: `fa2_lib.py`, `fa2_run.py`, `fa2_twins.py`, `td1_lib.py`, `td1_run.py`, `td1_skies.py`,
  `td1_twins.py`, `td1_second.py`, `fa1_*.py`, and the imported machinery (`pz1_scan.py`, `sx1_run.py`, DR4CS1
  `cs1_mocks.py`, `tr1_core.py`, the builder's `build_catalog.py`). `CITED_NOT_ARCHIVED.txt` does not list them either.
- The note's whole result rests on how the mocks are conditioned and how the companions are vetoed (all in that code).
- Fix: either archive the code at the pin, or list each code file by path and public commit in `CITED_NOT_ARCHIVED.txt`
  and print the repository URL in Section 7 and in `related_identifiers` (`isSupplementedBy`). The URL contains the
  account name, so the owner decides which.

**6. The Gaia acknowledgement and the DR4 data citation are missing.** Self-identified in the note's Limits and in README
item 2. ESA's data-use terms require the acknowledgement. It blocks publication as it stands. Fix: add the official text
and the DR4 release citation from the Gaia pages; a person must check both.

### SHOULD FIX

**7. "Its excess climbs in close pairs where the data's does not" overstates the data.** Places: Summary (2); Section 3
("What the model misses ..."); Section 5 reading (a), against; metadata.
- Evidence (`td1_results.json`):
  - The data's close level goes +0.001 (0-100) / +0.035 / +0.043 / +0.048 / +0.058 (250-300), then +0.054 / +0.054 /
    +0.032 / +0.034.
  - The close-level L1 slope is **+0.0075 +- 0.0043 per 100 pc**, against the central model's +0.0202 and LO's +0.0121.
  - The LO corner matches the close pool: residual -0.002 +- 0.005.
  - The kit README's own item 5 flags the "stays near +0.03 to +0.06" sentence in RESULT.md.
- Fix: "climbs less than the central model's (slope +0.008 +- 0.004 against +0.020 per 100 pc); the LO corner matches the
  close pool but not the wide pool".

**8. The close pool's own selection changes strongly with distance, and the close-pool and rise residuals sit where the
model's omitted physics is largest.** Places: Section 3 caveat ("the RUWE a close pair's own partner adds, left out");
Section 5 reading (b), for: "which is where the model falls short (the rise residual)".
- Evidence **[reviewer]**, close pool 0.3-2 kAU, from the catalogues:

  | | 0-100 pc | 450-500 pc |
  |---|---|---|
  | close / wide pair count | 2.56 | 0.42 |
  | median s | 0.68 kAU | 1.35 kAU |
  | share with theta < 3 arcsec | 0.00 | 0.55 |
  | share with theta < 2 arcsec | 0.00 | 0.20 |
  | median ruwe_max (close) | 1.054 | 1.046 |

- The rise's growth with distance (slope +0.021 +- 0.006 per 100 pc) is reading (b)'s main item. It depends on the close
  pool. At large distance the close pool is a small, pushed-to-wider-s population at small angular separations. That is
  where the partner's own light and wobble (left out of the model) act on RUWE and ipd.
- Fix: print these shares (from the catalogues, or have a lane compute them). Say that the close-pool and rise residuals
  rest on the least-modelled part of the detector. Weight the rise item in reading (b) accordingly.

**9. The zero-distance placement depends on the companion population; the note should say how much, so the
information-only TP6 distances cannot be mistaken for a result.** Places: Summary (3); Section 4, "Information only";
Section 5 reading (a), "leaving nothing at zero distance".
- Evidence (`td1_results.json` MOD `lim.wide.L1`, model with the data's weights): C +0.046, LO +0.020, F_lo +0.021,
  F_hi +0.091, HI +0.104. Against the data's +0.016 +- 0.014, the data sit about -0.3 sigma (LO) to -6 sigma (HI) from
  "companions only". The printed -1.8 sigma is the central population's.
- **[reviewer]**, assuming the template adds to the companions as the calibration tables suggest: TP6 + C minus C at L1 is
  +0.030 / +0.037. So the information-only TP6 distances (-3.7 / -4.3 sigma) become about -2.4 / -2.9 under LO and -0.8 /
  -1.2 with no companions.
- BL + C minus C is +0.105 / +0.112. So the bare-law word BELOW IT holds under every population: the data are at least
  about 6 sigma below BL with no companions at all, and still about 3.3 sigma below it with sigma widened 1.8x (D-FA2-01's
  worst factor).
- Fix: add one sentence per point. "Central population" goes after every "companions-only" placement. BL BELOW IT is
  robust to the population by this estimate, while the TP6 distances are not.

**10. "DR4FA2's independent code path" overstates the independence.** Place: Section 2, first sentence.
- Evidence: `fa2_lib.py` docstring: "Base loaders and the conditioned Newton sky machinery are DR4PZ1's (`pz1_scan`,
  imported read-only)". Check K1 requires the skies to equal ASX1's stored skies bit for bit. The samples are the same
  files.
- REPRODUCED therefore tests the matching and statistic code, not the sample construction or the mocks.
- Fix: "an independent implementation of the matching and statistic (same samples and the same 64 mock skies per sample)".

**11. The title asserts the trend; the robust result is the near-far difference.** Place: the title (also in the metadata).
- Evidence: D_UV is 5.68 sigma. The matched end-to-end difference d03 is 3.86 sigma, or 2.14 sigma with the lane's own
  widening (D-FA2-01). The adjacent matched differences are each below 2 sigma. The nine-slice climb is own-mix
  (finding 3).
- Fix, for example: "Gaia DR4 Wide Binaries: the Velocity Excess over Newtonian Mock Skies is Larger at 250-500 pc than
  within 250 pc at Fixed Acceleration". Keep "a post hoc distance profile ..." in the subtitle.

**12. The sample description omits the cuts that shape the statistic.** Place: Section 1, "Samples" (cut list from
`fa2.cuts`).
- Missing cuts (`pz1_scan.cut_win`; DR4FA2 criteria P1):
  - parallax S/N >= 40 for both stars;
  - abs(b) > 15 deg;
  - the orbital-motion cut Delta mu < 0.44428 parallax^1.5 theta^-0.5 + 2 sigma_Delta-mu (a 5 Msun Keplerian bound);
  - the two parallax-consistency cuts.
- The orbital-motion cut truncates vtilde, so the median is taken over a truncated distribution. **[reviewer]**:
  - the median noiseless ceiling in vtilde falls from 2.18 (0-100 pc) to 1.68 (450-500 pc), because far pairs are heavier;
    with the noise allowance, 2.21 to 1.78;
  - the share of pairs admitted only by the noise allowance rises from 0.000 to 0.010.
  
  So this cut trims a contaminant tail more at large distance (against the trend), and its noise allowance is small.
- Fix: list these cuts in one sentence and state their direction. Define "ipd <= 2" as ipd_frac_multi_peak <= 2 (%).

**13. Prior work over-attributes motives.** Place: Summary, "Several groups use nearby samples, and the look-up reads these
choices as resting on that expectation: within 130 pc [1], within 130 pc [6], D < 125 pc [2], d < 150 pc [4]".
- Evidence (PRIOR_ART.md B1):
  - Chae et al. 2026 [4] give "relatively nearby and thus have highest data qualities";
  - Chae 2023's 200 pc reason is that it "insures that two stars are separated more than 1 arcsec";
  - no reason is recorded for [1] Hernandez, Cookson, Cortes 2022 or [6] Cookson 2024;
  - only Hernandez 2023 [2] (and Cookson et al. 2026 [7], which adopts 130 pc) tie the limit to contamination.
- Fix: attribute a reason only where PRIOR_ART records one, and give it as the authors state it.

**14. Reference labels contradict how the note uses them.** Places: references [10] Shepherd et al. 2026 and [11] El-Badry
2024, labelled "partly read: fields seen only".
- The note quotes content from both: "RUWE detection ... 15 - 20% better at the closer of 125 pc vs 300 pc"; "RUWE is most
  sensitive to binaries that are nearby".
- PRIOR_ART.md section D gives arXiv 2612.01848 "READ ON THE PAGE (abstract and HTML part)". B1 and B2 give both as
  PARTLY READ with quoted content.
- Fix: label them "partly read (part of the full text)" like [4], [5], [7], [8], and mark the quoted statements as from
  the part read. The README's item 1 needs the same correction.

**15. The companion population is called "from memory", although its numbers match published distributions that the
look-up already holds.** Place: Section 3, "The model" (`td1.population`).
- log P = 5.03 +- 2.28 is the lognormal period distribution of Raghavan et al. 2010 (to be verified; PRIOR_ART C1 holds
  that paper, but not this number).
- PRIOR_ART C holds Moe & Di Stefano 2017 (0.50 +- 0.04 companions per solar-type primary, q > 0.1, log P < 8),
  Tokovinin 2014, and wide-pair higher-order fractions of 42-45 % (Law et al. 2010; Hartman et al. 2025).
- The model's fraction of 0.27-0.46 per star sits at or below these. Raising it (F_hi, HI) overshoots the data's wide level
  (finding 1). That tension says the detector must catch more companions than modelled if the literature fractions hold.
- Fix: cite the sources the population matches (after a person checks them). Say that the fraction is not calibrated
  against them, and state the tension.

**16. The detector's angular resolution is a single untested number carrying about half the model's trend.** Place:
Section 3, "The detector (PROVISIONAL): the resolution limit 1.2 arcsec ...".
- Evidence: the NR ablation (no angular resolution) removes 45 % of the model's D_UV, and DF removes 84 %. No variant
  changes RHO_RES or the ipd window.
- Gaia's resolution of close pairs and its completeness against separation and contrast are documented (to be verified:
  El-Badry, Rix & Heintz 2021; the Gaia DR4 documentation).
- Fix: state that no other resolution value was tried and that the model's climb scales directly with this number, or run
  a lane with 0.6 / 1.8 arcsec before publication.

**17. Archived lane files cite commits that are not on the public branch, and nothing maps them.**
- Evidence: the archived DR4FA1, DR4FA2 and DR4TD1 RESULT.md and json files (and DEPARTURES) cite e08b30c962, d9e9e793fa,
  4efa3a75d1, 3ef6458354, 60a5f13502, 2e32e4967e and others. I checked e08b30c962, d9e9e793fa, 4efa3a75d1 and 2e32e4967e:
  none is an ancestor of origin/main.
- The note's table prints their public equivalents (81c2540025, 090121b558, 5721c24af9, 3fc45d3a44 and so on; all
  verified on origin/main, in the order criteria < code < pre-data < result).
- A reader of the archive cannot check the "criteria before code" claims the lanes make.
- Fix: add a local-to-public hash map to the archive (README or `COMMIT_MAP.txt`), and say in Section 7 that the lanes'
  own files cite pre-push hashes.

**18. Undefined terms for an outside reader, against "Section 1 defines every term".**
- Undefined: G0; T_N and T_S (in the status words); "cut 12", "cut 13", "cut 15"; "RV screen"; "noise Cholesky" and
  "orbit pool" (the `ctx.skies` parenthesis); "5.41" (in "kappa = 1/2 and 5.41 FITTED"); "rule 6 and P9 stay ADOPTED";
  "registered DR4 wide-binary labels ... UNDECIDED"; "template H2 of analysis DR4SX1"; theta in the DR4XA1 sentence of
  Section 6.
- Fix: define each in a few words, or group the record-internal status labels in a footnote that says they are internal
  bookkeeping.

**19. Obvious references are missing (to be verified; content not asserted here).**
- Gaia Collaboration, the mission paper and the DR4 release paper.
- El-Badry, Rix & Heintz 2021. The builder uses its Delta mu / sigma formula ("El-Badry eq. 3-4") and its chance-alignment
  approach; it is in PRIOR_ART as PARTLY READ.
- Pittordis & Sutherland 2023 (PRIOR_ART A12, read on the page: d < 300 pc, G < 17, the same magnitude limit as here).
- Chae 2024 (A5 / A6), for balance on the anomalous side.
- Raghavan et al. 2010 and Moe & Di Stefano 2017 (finding 15).
- Lindegren et al. 2021, the parallax zero point that the Z checks rest on.
- Hwang et al. 2022, wide-binary eccentricities; the mocks assume thermal.

### OPTIONAL

**O1. Add the noise-model numbers that strengthen the central claim. [reviewer]**
- Wide pool, median of the smaller parallax S/N per slice: 740, 361, 230, 177, 151, 134, 122, 114, 113. Distance errors
  are therefore at most about 1 %. Lutz-Kelker / Malmquist shifts and migration across cells or the 250 pc edge are
  negligible.
- The median proper-motion noise in vtilde units is 0.008 (0-100 pc) to 0.047 (450-500 pc), against a median vtilde of
  0.53-0.60.
- Even proper-motion errors understated by a factor of 2 would add only about (4 - 1) x 0.047^2 / 0.6, roughly 0.01, at
  450-500 pc. This is consistent with E4 (errors x1.2 moved D_UV by -0.003).

**O2. Show that D_UV is present at every acceleration.** **[reviewer]**, from the per-cell table in `fa2_results.out`
(cells with n >= 20 in both, inverse-variance weighted; the total reproduces +0.0739 +- 0.0130 from the 3-decimal cells).
D_UV by g_N bin, lowest to highest: +0.075, +0.088, +0.066, +0.115, +0.061, +0.039 (each +- 0.030-0.034).

**O3. State the pipeline's own chance-pair estimate.** **[reviewer]**: the mean R_chance per wide pair falls with distance,
from 9.4e-4 (0-100 pc) to 2.5e-4 (450-500 pc). By the catalogue's own model, chance pairs are at most 0.1 % per slice. Say
this, with P4's caveat, where reading (a) lists chance pairs as an unmodelled distance-growing effect.

**O4. Give the sign of the mass-scale effect where it is known.** DR4FA1's caveat (WMC1: catalogue masses too low for faint
M dwarfs) would raise the data's excess in the nearest, M-dwarf-dominated slices (finding 3). Correcting it would steepen
the rise and lower the L1 limit. The metallicity sign is not fixed by the lanes.

**O5. Legibility.** Table 1 is scaled by `\resizebox` to about 6 pt (checked on a 70 dpi render of page 3). Split it into
wide and close / rise, or drop the d_med column. A one-panel figure of the matched differences would help a referee.

**O6. Small wording points in Section 2.**
- The SMOOTH TREND rule as printed omits the conditions d01 > 0 and d23 > 0 and "not STEP" (`fa2_lib.q5_eval`).
- "DR4FA1 gave +0.0734 +- 0.0130 (word REPRODUCED; ...)" puts DR4FA2's word after DR4FA1's number. Move it.

**O7. Define sigma_eff inline in Section 4's power sentence.** The "2.20 / 2.66 sigma_eff" uses the power table's
sigma_eff (median own sigma of the C skies, D-TD1-01 item 5), not the sigma_eff the section defines (max of data sigma and
SD_C).

**O8. Publish gate.**
- The decision gate cannot tell an owner-written file from an agent-written one: every commit has the same git identity.
  That is a process risk, not a code fix. It is worth one line in the README.
- The gate does not check that the file lies in `closure_2026_12_04/`, as the README instructs.
- The refusal test's post-decision run stopped at the first committed-at-HEAD gate (`WBD1_audit.out` was uncommitted when
  it ran). So the archive-at-HEAD and metadata gates have never been exercised; re-run it now that 4b7bac43f4 is
  committed.
- I found no route to a token read or a network call before the gates. `publish()` (the only token and helper use) is
  reached only after `gates()` returns. `--check` exits before it. The audit subprocess imports no network module.

**O9. Lean coverage.**
- `wide_level_within_one_sigma_close_and_rise_not` certifies the overall residual only. "Matches the wide-pair excess
  slice by slice" (all nine |z| < 2; largest 1.56) is not certified.
- Findings 2, 3 and 4 are prose or semantic errors that no arithmetic certificate or numeric audit can catch.

**O10. Reading (a)'s "for" column.** "No check removed the trend, but several distance-growing effects were not modelled"
is an open item, not evidence for (a). Move it to the right-hand column, or to "what this note does not show".

## Checked and found correct

- Every number in the Summary, Section 1 counts (23,524 / 27,418; 8,409 / 15,360), the Section 2 check table (values,
  sigmas, percentage changes recomputed from `fa2_results.json`, e.g. E2b +1.5 % printed +2), the zero crossing +0.331 +-
  0.056, the four slice differences with z and widened z (1.82 / 1.48, 3.32 / 3.32, 1.95 / 1.56, 3.86 / 2.14, 1.27 /
  1.18).
- Table 1 (all nine rows, three pools, residuals, z, means; checked against `td1_results.out` and exact sigmas in json),
  the Q1 values (C, HI, LO, F_hi; f and z), ablation shares (84 / 45 / 20 %), the kept-fraction ratio 2.0, the veto rates,
  the added velocities.
- The Section 4 table and words (all 12 forms; BL BELOW IT 15 of 16, the exception rise D canonical); sep, P_AT, false AT;
  zN / zC / zT.
- The second-path miss (0.0189 against 0.0180).
- Frozen words verbatim and first on page one; the information-only labels; footing pairs everywhere a number depends on
  the footing; kappa = 1/2 and 5.41 stated FITTED; nothing adopted; no registered label changed.
- None of "confirms / supports / rules out / closes / proves" in the TeX.
- No home path, e-mail address or username in the PDF text, TeX or metadata.
- The 14 commits in the note's table are all on origin/main, in the order criteria < code < pre-data < result per lane;
  the pin f0d7a2c8d1 is on origin/main.
- `compile.txt` carries the sha256 of `WBD1.lean` (af7086ef...), matching the file.
- The prior-work numbers (Chae 2023 delta and f_multi; Cookson et al. 2026; Chae et al. 2026; Shepherd et al. 2026) match
  PRIOR_ART.md.
- The publish script: no token or network before the gates; the decision gate checks the name, date, negation, the line
  exactly once, standalone commits, and history order; resume refuses published or foreign drafts.
- The lanes' design: per-pair conditioned mocks with the same cuts (`pz1_scan.cut_win` inside the rejection loop),
  each sample against its own mocks, companions vetoed inside the same rejection loop (`td1_lib.sky_cx`), the model pushed
  through the data's cells and weights, and the L1 sigma calibrated on mocks (SD over N skies 0.0135 against median sigma
  0.0123; over C skies 0.0130 against 0.0137).

## Could not check

- The release-day description of the 250 pc sample and how U's extract was built, beyond DR4FA2's P1-P11 table and
  DR4CS1's criteria (read in part). The R_chance routes of U and V (P4) were not traced.
- `tr1_core.py` internals (`draw_companions`, `H4.relative_orbit_fit`, `model().ruwe0 / sig_eff`): read only through
  `td1_lib.star_response_x`.
- The Lean compile itself (not re-run; only the sha256 tie was checked) and the mutant output beyond its first lines.
- Every reference against its source (no network). The Raghavan et al. 2010 period distribution and Gaia's
  pair-resolution numbers cited in findings 15, 16 and 19 are "to be verified".
- Whether the model's close-pool overshoot comes from the partner-RUWE omission (finding 8 gives the selection shares only;
  no model was run).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
