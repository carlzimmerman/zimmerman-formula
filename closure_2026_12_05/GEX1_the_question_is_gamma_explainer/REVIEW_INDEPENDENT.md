8 MUST FIX, 18 SHOULD FIX, 10 OPTIONAL.

# GEX1 "The Question Is γ": independent hostile review (2026-12-05)

The reviewer did not write the kit. It reviewed the kit as committed at ee2407f192 (local; the GEX1 commits are not yet on
origin/main). Every source was read with `git show origin/main:<path>`. origin/main was 451613e976 at review time. Each source
file the kit pins at fce7de0c04 is byte-identical between fce7de0c04 and 451613e976 (`git diff --stat` is empty). PDF pages
were rendered to PNG at 110 dpi and inspected. Each chart PNG was inspected at full size. Scratch:
`closure_2026_12_05/GEX1R_review_scratch/` (bulky files under the git-ignored `work/`).

This review changes no kit file. It ran `GEX1_publish_refusal_test.py` once, after reading it (no network, no token).
That run rewrites two committed kit files, `GEX1_publish_refusal_test.out` and `gex1_audit.out`, so both were backed up
first and restored byte for byte afterwards. `git status` of the kit is clean. `GEX1_publish.py` was only read, never run.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

---

## MUST FIX

**M1. The headline quantity γ is defined as something the registered γ is not (section 1, section 3 table, Chart 1 axis).**
- **Where.** TeX lines 35-36, Chart 1 x-axis. Section 1 defines γ = speed seen / speed Newton predicts, and Chart 1's axis says
  the same.
- **The source.** The registered γ is something else:
  - `closure_2026_12_04/DR4PG1_most_precise_gamma/FROZEN_CRITERIA.md:25`: "gamma exactly as the registered pipeline defines it:
    the asymptotic velocity boost g_inf of the declared shape".
  - `ARA5_dr4_shape_test/RESULT.md` writes it gamma_inf throughout.
- **Why it matters.** It is a fitted amplitude of a fixed shape, read at the lowest accelerations. It is not a sample-wide
  speed ratio. A reader therefore cannot reconcile γ − 1 = 0.1375 / 0.1575 with section 5, where the excess r_b is 0.03-0.10
  per bin and one constant is +0.044. On the definition given, the two should be about equal. This is a skipped step that
  makes the numbers look inconsistent.
- **The toy is not the issue.** The toy plants a uniform boost, so for the toy the simple definition is exact.
- **Change.** After the displayed formula, add: "The project's registered pipeline reads γ in a more careful way. It assumes a
  fixed shape for how a boost would switch on as the pull between the stars weakens. It then reports the boost that shape
  reaches for the weakest pulls. A plain average over all pairs (the r_b of section 5) therefore comes out smaller than
  γ − 1." Change Chart 1's axis label to "γ (registered pipeline: boost at the weakest pulls)".

**M2. The screened prediction is quoted as γ − 1, but the sealed numbers are a ratio of pulls, not of speeds (section 2).**
- **Where.** TeX lines 61-64: "Its sealed prediction for Gaia DR4, at 20,000 AU, is γ − 1 = 0.00001985 (canonical) and
  0.00001789 (alt). An earlier calculation, with a screening length of 24 pc, gave 0.0000081."
- **Evidence.**
  - `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md:19,21` tabulates γ_r − 1, and
    `CQ2_v3s_dr4_seal/README.md:24` says "relative anomalous acceleration is G M_tot F(r/L★)/L★² and γ_r − 1 = (r/L★)² F".
  - `cq2.py:60` takes the speed ratio as the square root of the pull ratio.
  - `covariant_push_2026_10_22/C6_literal_cassini/README.md:47` quotes γ_v − 1 = 8.1e-6, a speed ratio.
  - Check: 1.985e-5 × (21.682/24)² / 2 = 8.10e-6. C6's number is CQ2's pull ratio, rescaled to 24 pc and halved. The text
    makes the two look like the same quantity, differing only by the screening length. In speed, the sealed value at
    20,000 AU is about 0.00001 (canonical) and 0.000009 (alt).
- **Also missing.**
  - 21.7 / 22.8 pc is the "L★ floor" (SEALED_PREDICTION.md:13). A larger length lowers the number as L★⁻².
  - The seal has a second reading, V3S-MOVE: γ_r ≡ 1, "Newton exactly" (line 15).
- **The "at most" survives.** "γ = 1.00002 at most" happens to survive the correction: the largest pull ratio in the window
  is 4.45e-5 at 30 kAU (line 19), which is about 2.2e-5 in speed.
- **Change.** Replace lines 61-64 from "Its sealed prediction" with: "Its sealed prediction for Gaia DR4, made with the
  shortest screening length it allows, is that at 20,000 AU the pull is stronger than Newton's by 0.00001985 (canonical) or
  0.00001789 (alt). In speed that is about half as much: γ − 1 ≈ 0.00001. A longer screening length gives less. An earlier
  calculation with 24 pc gave γ − 1 = 0.0000081. If the pair is moving, the sealed reading is Newton exactly. Across 2,000 to
  30,000 AU, γ stays below 1.00003: Newton, for any measurement Gaia can make."

**M3. Clue 1 gives the registered law's predicted rise as 0.15 to 0.26, but that range spans three models and both footings.**
- **Where.** TeX lines 128-130.
- **The source sentence.** `closure_2026_12_03/ARA5_dr4_shape_test/RESULT.md:66` says "Every unscreened external-field law
  (M1, M2, M4b) predicts r_b rising to 0.15-0.26 beyond 7 kAU, while the measured bins stay at 0.05-0.10".
- **What the registered form itself predicts.** Only M1 is the registered form, "M1 Arm A (QUMOND, registered nu, 1.778e-10)"
  (RESULT.md:29). Its predicted r_b beyond 7 kAU (`ara5.out:48,76`):
  - canonical: +0.151, +0.157, +0.155, +0.157;
  - alt: +0.186, +0.195, +0.193, +0.194.
- **Where 0.26 comes from.** It is M2 / M4b on the alt footing (`ara5.out:77,79`).
- **The measured range.** "0.05 to 0.10" holds only beyond 7 kAU. The first two bins are +0.031 and +0.029
  (`DR4NZ1_noise_inflation/RESULT.md:55-56`).
- **Change.** "The registered form of the unscreened law predicts an excess that rises to about 0.16 (canonical) or 0.19
  (alt) beyond 7,000 AU. Beyond 7,000 AU the measured bins sit at 0.05 to 0.10 (lanes ARA5 and DR4NZ1)."

**M4. Section 6's conclusion reverses what DR4PG2 found (section 6 last line; repeated in the Zenodo description).**
- **Where.** TeX line 177: "So counting more pairs is not what limits the answer. Knowing the hidden companions is."
- **What DR4PG2 says.**
  - `closure_2026_12_04/DR4PG2_per_pair_companion_likelihood/RESULT.md:47`: "**What fails is the template, not the
    companions.**"
  - Lines 58-59: "So the accuracy problem has moved. Companions are handled to within half an error on every population
    tried. A boost is not yet recovered to the 0.2-sigma mark."
  - DR4PG1 lists three accuracy problems, not one: companions, calibration and the second path (RESULT.md:33-42).
- **Change (PDF).** "So counting more pairs is not what limits the answer. Modelling is: both the hidden companions and the
  shape of the boost itself."
- **Change (description).** Replace "counting statistics are not the limit, knowledge of hidden companions is" with "counting
  statistics are not the limit; modelling the hidden companions and the boost's shape is".

**M5. The registered replication on 13,111 new pairs is left out, although it bears directly on Clue 5.**
- **The record.** `closure_2026_12_03/GAIA_DR4_VERDICT_PAGE_2026-12-03.md:33`: "Wide binaries, 250-500 pc shell (replication)
  | **UNDECIDED / UNDECIDED** | gamma-hat 1.0525 / 1.0450 on 13,111 new pairs; neither replicates nor refutes the 250 pc
  size".
- **More detail.** `closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md:3-5,21-22`:
  - γ is "about 1.7 to 2.3 sigma below what the 250 pc value (1.1375 / 1.1575) would give in the shell";
  - the registered secondary r_b is "**NOT REPLICATED** (it lies 4.2 / 3.6 sigma ABOVE the 250 pc-size prediction)".
- **Why it matters.** This is the only other registered (pre-data) DR4 wide-binary word. The explainer quotes only the post hoc
  result that farther pairs carry more r_b excess. The registered farther-shell γ is the lower one. A reader of Clue 5 gets
  half the picture.
- **Change.** Add to section 3, after the table: "The project also registered a repeat on 13,111 different pairs at 250 to
  500 pc. They read γ = 1.0525 (canonical) and 1.0450 (alt): again UNDECIDED. That is about two sigma above Newton, and 1.7
  to 2.3 sigma below what the 250 pc value would give there. So the repeat neither matches nor contradicts the 250 pc
  reading." In Clue 5 add: "(In γ, the registered repeat at 250-500 pc read lower, not higher; see section 3.)"

**M6. The clue list leaves out the record's strongest results on both sides, and the ones it leaves out tilt the table
(section 5, section 7 table).**
- **Left out although they cut against reading (a).**
  - The verdict page's own summary (`GAIA_DR4_VERDICT_PAGE_2026-12-03.md:22-23`): "The wide-binary excess points at the data,
    not at gravity ... sitting in the fainter, redder, higher-RUWE stars".
  - Its line 53: ASX1 "an ARTEFACT FINGERPRINT at 4.7-11.2 sigma ... The brightest third sits near Newton".
  - `closure_2026_12_03/DR4TR1_hidden_triples_forward_model/RESULT.md:131-134`: "A standard population of hidden inner
    companions ... gets the overall size of the r_b excess right: the central population predicts +0.091 ..., where the data
    read +0.086 +- 0.006. It also makes the excess nearly flat with separation".
- **Left out although they cut against reading (b).**
  - The same TR1 file, lines 135-137: the population "predicts too much excess in close pairs ... and therefore too small a
    rise (+0.014 against +0.032 +- 0.008, 2.3 sigma). It puts too little in the shell's high-RUWE wide pairs (+0.14 against
    +0.23, 5.7 sigma)".
  - `DR4HC1_hidden_companion_diagnostics/RESULT.md:38`, H5: inside 250 pc the excess does not follow distance (+0.010 +- 0.020,
    +0.52 sigma).
- **Labels.** Each item is POST HOC, and TR1 is NO WORD (twin failed). Label them as such.
- **Change.** In section 5 add "Clue 6: star properties (lanes ASX1 and DR4TR1)": "The excess grows with signs of poorer Gaia
  measurements (faintness, colour, RUWE, excess noise), at 4.7 to 11.2 sigma. The brightest third of pairs sits near Newton.
  A standard population of hidden companions, with Newton's gravity, gives about the right overall size (+0.091 against
  +0.086) and a nearly flat shape. But it gives too little rise with separation (2.3 sigma) and too little excess in the
  farther high-RUWE pairs (5.7 sigma)." Add one row to the section 7 table:
  - clue: "star properties (Clue 6)";
  - (a): "not expected: gravity does not know a star's measurement quality";
  - (b): "expected, and a standard companion population gives about the right size; but it misses the rise and the far
    high-RUWE pairs".
- **Distance.** Add H5 to Clue 5: "Inside 250 pc alone, nearer and farther halves do not differ (+0.010 +- 0.020)."

**M7. The Zenodo description says more than the PDF.**
- **The sentence.** "the excess is roughly constant over 2,000-30,000 AU, already present below 2,000 AU, and larger in
  lower-mass pairs, in pairs with poorer Gaia fit quality and in more distant pairs".
- **What the PDF limits it to.** The PDF's Clue 5 restricts the distance statement to "At matched acceleration and star type"
  and to the post hoc statistic r_b.
- **What the description omits.** The registered shell γ is lower farther out (M5).
- **Also.** The description carries M4's misreading.
- **Change.** "... and larger in lower-mass pairs, in pairs with poorer Gaia fit quality and, at matched acceleration, in
  pairs farther from us (a registered repeat at 250-500 pc read a lower γ, also UNDECIDED)". Apply M4's fix to the
  "counting statistics" clause.

**M8. The README archived for deposit says it was never uploaded, and it is the internal kit README.**
- **Where.** `GEX1_archive_2026.zip` member `GEX1/README.md:3-5`: "**DRAFT, NOT PUBLISHED.** Nothing in this folder has been
  uploaded anywhere. ... Publishing is the owner's act and needs his separate word".
- **Why it misleads.** On deposit this becomes false inside the deposited file. The same README walks a stranger through
  writing an owner-decision file and running the publish script (lines 113-125).
- **Also archived.** `GEX1_publish.py` and `GEX1_publish_refusal_test.py`, which import a token helper by repository path. The
  description's file list does not mention them.
- **Change.** Archive a reader-facing README instead. Keep: what it is, the TOY / record split, the run table for the four
  outsider scripts, the pair-table format, the NOT RUN query and the sources. Drop the deposit and owner sections. Either drop
  `GEX1_publish.py` and `GEX1_publish_refusal_test.py` from the archive, or list them in the description as "the deposit
  tooling (needs the repository; not for readers)".

---

## SHOULD FIX

**S1. "+0.041 in γ" is computed by the kit, not quoted, and the PDF does not say so (section 6, Chart 5 panel A).**
- **The source.** `DR4PG1_most_precise_gamma/RESULT.md:35` gives "A_TP6 = +0.57". Line 16 gives "gamma (declared shape;
  = 1 + 0.0725 A_TP6)".
- **The arithmetic.** It is right: 0.57 × 0.0725 = 0.0413. The label is only in `data/facts.json` ("derived") and in
  `data/c4_precision.csv`.
- **Change (text).** "read a boost of A = +0.57 on the lane's scale, which is about +0.041 in γ on the canonical footing (our
  conversion, by the lane's rule γ = 1 + 0.0725 A)".
- **Change (Chart 5A).** Label the bar "companion bias of the earlier estimator (converted from A = +0.57)".

**S2. "With perfect knowledge of everything else" overstates the bound (section 6).**
- **The source.** `DR4PG1_most_precise_gamma/RESULT.md:27-29`: "Suppose each pair's Newton velocity distribution is known from
  its own mock skies, and the only unknowns are a level per star type and a term per distance slice (L2)."
- **Also.** The bound is on 49,612 pairs (0-500 pc, 0.3-30 kAU). The registered error is on 7,416 pairs. Chart 5A puts them
  side by side without saying so.
- **Change.** "If each pair's Newtonian behaviour were known exactly from its own mock skies, no method could ..." Panel A
  labels: "information limit, 49,612 pairs" and "registered fit error, 7,416 pairs".

**S3. The radial-velocity clue against (b) is given without its power caveat (section 7 table, row 4).**
- **The source.** `DR4HC1_hidden_companion_diagnostics/RESULT.md:73-75`: "Power is very unequal: the low half's median RV
  error is 4.1 km/s ... so it sees only companions that induce more than about 12 km/s".
- **Change.** "... the large RV differences sit in the high-mass half (a weak test: in the lower-mass half it sees only very
  close companions)".

**S4. "44 ± 8 %" carries no word, and "only" tilts the row (section 7 table, row 6).**
- **The source.** The number is DR4TD1's (`closure_2026_12_04/DR4TD1_distance_trend_and_companion_model/RESULT.md:174`):
  "**NO WORD (the second path failed, D-TD1-02).** The frozen rule alone reads THE COMPANION MODEL PREDICTS PART OF IT (f = 44
  +- 8 %)". Its HI and LO corners give 63 ± 12 % and 34 ± 7 % (line 175). WBD1's description calls the model "provisional"
  (`WBD1.zenodo.json:14`), and the quoted words match.
- **Change.** "but a provisional companion model (its own check failed, so no word) makes 44 ± 8 % of the difference
  (34-63 % across its population range)".

**S5. The DR4PG2 case with both a boost and companions present is left out (section 6).**
- **The source.** `DR4PG2_per_pair_companion_likelihood/RESULT.md:55-56`: "the TC skies read 0.75 / 0.78 (TP6) and 0.70 / 0.68
  (BL) where the truth is 1". This is the realistic case, and it is larger than the 6-20 % quoted.
- **Change.** Add: "With both a planted boost and companions, it read the boost 22 to 32 % too low."

**S6. "What UNDECIDED means" gives the wrong cause, and an alt-footing line against the adopted theory is left out
(section 3).**
- **The cause.** UNDECIDED follows from the 3-sigma lines (`outcome_map_dr4.out:4,11`): "law-first excluded if gamma-hat <=
  0.9727; screened excluded if >= 1.1887" (canonical) and "<= 1.0201 / >= 1.1716" (alt). The sentence "the pipeline ...
  cannot tell a real boost from contamination. So the label is neither a pass nor a fail" makes contamination the cause.
- **Left out.**
  - On the alt footing the reading is 0.25 sigma short of the screened-exclusion line ((1.1716 − 1.1575)/0.0572).
  - One registered robustness variant reads "(e) SCREENED_EXCLUDED" (`outcome_map_dr4.out:12`).
  - Both cut against the adopted screened action, and equally against standard gravity.
- **Change.** "What UNDECIDED means. The rule would have excluded the screened action and standard gravity if γ had been
  three sigma above 1: at 1.1887 or more (canonical) or 1.1716 or more (alt). It would have excluded the boost if γ had been
  three sigma below the band. Neither happened. On the alt footing the reading came within a quarter of a sigma of the first
  line, and one of the registered robustness variants did cross it. Separately, the pipeline cannot tell a real boost from
  contamination (section 4)."

**S7. "A value inside the band means 'boost'" contradicts section 4 (section 2 line 67; section 8 lines 219-220).**
- **Change (section 2).** "A value inside the band is what the boost would give; a value of 1 is what no boost gives. Section
  4 shows why the real answer is harder."
- **Change (section 8).** "a γ inside the band, from pairs known to be clean, would be the boost the unscreened law
  registered ..."

**S8. The eccentricity assumption is never mentioned, though the record shows it moves r_b by more than the signal.**
- **The source.**
  - `DR4SX1_rb_outside_2_30_kau/RESULT.md:156`: "The model is thermal Newton. Flat vs thermal moves every bin by about 0.12."
  - At the measured eccentricity law the close-pair excess remains, +0.0685 +- 0.0075 (`DR4EC1.../RESULT.md`, word section;
    NO WORD, twin failed).
- **Where to fix.** The toy and `gamma_from_pairs.py` assume thermal eccentricities, and the text never says it.
- **Change.** Add to reading (b): "... or a different mix of orbit shapes from the one the mock pairs assume". Add to the
  `gamma_from_pairs.py` docstring and the README: "The result depends on the assumed eccentricity distribution (thermal here).
  The project found that flat versus thermal moves r_b by about 0.12 (lane DR4SX1)."

**S9. Terms used before they are explained (read as a bright school student).**
- **Section 2.**
  - **ρ, G, c** in a₀ = κc√(Gρ). ρ is never named; say "ρ is the density of the universe's dark energy" if that is the
    record's meaning, or drop the formula.
  - **"registered"**: used in section 2 before section 3 explains it.
  - **"sealed prediction"**: not explained.
  - **"screened action"** (Chart 1 label, section 8): "action" is never explained. Use "the screened theory".
  - **"footing"**: defined, but not why there are two.
- **Section 3.**
  - **"known systematics"**: not explained.
  - **"pipeline"**: used before it is explained.
- **Section 4.** **"brown dwarf"**: not explained.
- **Section 5 onward.**
  - **"lane"**: project jargon. Clue 1, "(lanes ARA5 and DR4NZ1)", and every later clue use it, and it is never explained.
    Add at the start of section 5: "Each follow-up analysis is called a lane and has a short code name, such as ARA5."
  - **"Newton + Gaia noise"** (Charts 3 and 4): never explained as Newtonian mock pairs with Gaia's measurement errors added.
  - **"matched acceleration", "star type", "one common mix of stars"** (Clue 5).
  - **"RV" / "radial-velocity"** (table row 4).
  - **"chance alignments"** (section 7).
  - **"slight boost" and "bare law"**: section 6 names them, Chart 5 uses them, and nothing explains them. Suggested wording:
    slight boost = "the pipeline's fixed boost shape at a smaller size (γ about 1.07-1.09)" per
    `DR4JM1.../RESULT.md:106`; bare law = "the unscreened law".
  - **"NO WORD"**.
- **Chart 2.** **"density"** (y-axis); **"projected speed"** (x-axis).

**S10. Sentences over about 30 words. Split each.**
- §5 "Most of them use r_b: in a group of pairs, the typical speed ratio of the real pairs divided by that of Newtonian mock
  pairs, minus 1." (about 33 words)
- §5 Clue 1, the sentence on the registered form (32).
- §5 Clue 4 "The lane's own word is MIXED: ..." (33).
- §8 "What each outcome would mean for the project: ..." (about 40).
- §3 "What UNDECIDED means" is short, but its third sentence carries the causal "So" (S6).

**S11. Chart 3 does not show what Clue 1 compares.**
- **Why.** The text contrasts the measured bins with the registered law's rising prediction, but the chart shows only the
  measurements, Newton + noise and the constant.
- **Change.** Add two lines from `ara5.out:48,76`: "registered unscreened law, canonical" and "..., alt" (M1 rows). Caption:
  "The black dots sit above the Newton line by about the same amount in every bin; the unscreened law's registered form
  (coloured lines) rises well above them beyond 7,000 AU."
- **Bounds.** Both footings are drawn as separate lines, never combined.

**S12. Chart 5 panel B is hard to read.**
- **The problems.**
  - Rows are labelled "slight boost, canonical" and so on inside a panel titled "no boost". The row names are the shapes the
    estimator fitted for, not what was planted.
  - A legend floats in the data area: "earlier estimator" / "per-pair companion model".
  - A second label, "companion model", names the same diamonds.
  - "earlier estimator: false signal" sits beside the points.
- **Change.** Retitle the rows "fitted for: slight boost (canonical)" and so on. Move the legend below the axis and delete the
  duplicate "companion model" text.

**S13. Chart 4 (file C2) labels.**
- **The problems.**
  - "+0.110 ± 0.018" runs past the right edge of the axes.
  - "Newton + Gaia noise" is squeezed under the lowest error bar and against the axis.
  - At 0.84 of the text width the PDF fonts come out about 6-7 pt.
- **Change.** Set the x-axis limit to 0.20, move the Newton label to the top of the dashed line, and raise the base font
  to 10.

**S14. "Run it yourself" overclaims.**
- **Where.** TeX line 223: "Every chart and number here can be re-made with the Python files".
- **Why.** The record's numbers are quoted, not re-made. `gex1_sources.py` needs a full copy of the project repository, and
  the PDF gives no way to find one. An outsider with the archive cannot run it.
- **Change.** "Every chart can be redrawn, and the toy re-run, with the Python files that come with this explainer ...
  `gex1_sources.py` (it needs a copy of the project's repository) shows the file and line each quoted number came from."

**S15. The chart PDFs are not byte-reproducible.**
- **Evidence.** Re-running `gex1_charts.py` gave PNGs identical to the kit's, but every chart PDF differed in 4 bytes. With
  the `/CreationDate (D:...)` entry removed, C4 is identical.
- **Does it matter.** For the deposit, little: the archive does not contain the charts. But the explainer PDF embeds them, so
  a rebuild changes the explainer's md5. The build and publish gates then refuse, which is safe but surprising.
- **Change.** In `gex1_charts.py` line 38 use `fig.savefig(..., metadata={"CreationDate": None})` for the PDF. Build the TeX
  with a fixed `SOURCE_DATE_EPOCH`.

**S16. The toy's hidden companions are placed where they would not be hidden.**
- **Where.** `gamma_toy.py:42`: COMP_A = (100, 3000) AU.
- **The problems.**
  - The inner orbit is drawn independently of the outer one, so it can be wider than the outer orbit (outer a can be about
    1,000-2,000 AU at s ≥ 2,000 AU). Such triples are dynamically impossible.
  - At the toy's 50-200 pc, a companion at 3,000 AU sits 15-60 arcsec from its star. Gaia would see it, unless it is very
    faint. Companion masses go up to 0.4 of the host (`gamma_toy.py:41`).
  - So the text's "too faint, or too near its star, to be seen" does not describe the toy's population.
- **What is right.** The two effects the text names are coded correctly: the added mass is in the wide orbit
  (`gamma_toy.py:96`) but not in the observer's prediction (line 116), and the host's reflex speed is added with the right
  sign (lines 100-104).
- **Change.** Use COMP_A = (10, 300) AU (periods of decades to millennia, long against Gaia's baseline), require
  a_in < a_out/10, and re-run. Or say in section 4 that the toy's companions are placed for visibility of the effect, not
  realism (the present sentence covers size, not placement).

**S17. The recorded refusal-test output is stale.**
- **What a fresh run gives.** Run once, after reading the script: it opens no socket (sockets replaced first) and guards token
  and helper opens. It exits 0 with "REFUSAL TEST: PASS" and "network calls 0, token / helper opens or specs 0". Line 29 now
  reads: "[PASS] post-decision gates, decision forced to pass, --check: no token, helper or network (gates passed (--check
  would exit here))".
- **What the recorded file says.** "(REFUSED: GEX1_the_question_is_gamma_2026.pdf is not committed at HEAD as it is on disk
  ...)".
- **What it means.** At ee2407f192, every gate except the owner's decision file passes.
- **Change.** Re-record the `.out` after the fixes. Any fix rebuilds the kit, and the decision must then follow the new last
  commit, which the gate already enforces. The fresh output is kept in
  `closure_2026_12_05/GEX1R_review_scratch/refusal_test_fresh_run.txt`.

**S18. Archive contents.**
- **What is included.** The archive carries `gex1_audit.py`, `gex1_build.py` and `gex1_sources.py`, which an outsider cannot
  run. The README says so only for `gex1_sources.py`.
- **Change.** In the reader-facing README (M8), mark each "needs the project repository".

---

## OPTIONAL

**O1. Publish-script gates.** The gates are GLN1's, but two patterns are loose.
- The negation pattern does not catch a bare "not yet", "cancel", "revoke" or "rescind". The README's list ("no 'do not',
  'not yet' ...") promises more than `NEGATE` checks.
- `AFFIRM` accepts an indented line, so a file that quotes the README's instructions passes the line check. The README
  already warns that an agent could write the file. Consider adding `\bnot yet\b|\bcancel|\brevoke|\brescind` to `NEGATE`,
  and requiring the line at column 0.

**O2. Toy errors.** The toy's bootstrap leaves out the reference median's own Monte Carlo error (about 0.1-0.2 %). That is
negligible here; say so in the docstring.

**O3. Parsec size.** Give a number: "1 pc is about 206,000 AU; the widest pairs here are 0.15 pc across."

**O4. Chart file names.** The files C1-C5 do not match the explainer's chart numbers (README explains). Renaming would help
outsiders.

**O5. Chart 1 caption.** Say that the bars are ±1 total σ (fit and systematics).

**O6. Band sources.**
- The band's upper ends (1.1814 / 1.2267) are pinned to ARA3's FROZEN_CRITERIA, a post-data file that cites "Arm A's
  registered band".
- The floors are also in the release-day outcome map's frozen rows (`outcome_map_dr4.out:2`). Pin the floors there.
- Cite the pre-data registration for the upper ends.

**O7. README query sketch.** Without a magnitude or sky limit the query returns a very large table. Suggest an asynchronous
job, and note that masses from absolute magnitude need an extinction correction. The sketch is clearly marked NOT RUN, and
the separation formula (angle / parallax) is right.

**O8. Faint versus bright.** `DR4NZ1.../RESULT.md:86-88`: in γ (not r_b), the bright half reads the higher value. "The noise
bias in gamma is largest in the faint half ..., and that half's gamma-hat is not the larger one." This nuance against a
simple contamination story could go in Clue 6 (M6).

**O9. Description house line.** The description ends "Rule 6 and P9 stay ADOPTED" and "5.41 FITTED". Neither appears in or
is explained by the PDF. It is house style, but a stranger reads it as unexplained jargon. Consider "(project bookkeeping
line)".

**O10. A number for "a difference remains".** Table row 4 says "at matched acceleration a difference remains". Give the
number: `DR4HC1.../RESULT.md:40-41`, +0.055 +- 0.026 (+2.10 sigma; +2.04 to +3.69 over seeds 7-16).

---

## The Zenodo description, printed in full (from `GEX1_zenodo_metadata.json`)

> <p><b>Explainer for a general reader. AI-assisted research programme; not peer reviewed. No new measurement: every data
> number is quoted from the project's committed files, and the simulation is a toy. The registered Gaia DR4 wide-binary label
> is UNDECIDED on both footings (canonical and alt, never pooled). kappa = 1/2 is FITTED.</b></p><p>gamma is the speed of a
> wide binary star pair divided by the speed Newton's gravity predicts; Newton gives gamma = 1. The project's galaxy law, used
> unscreened, registered a band before the data (1.1614-1.1814 canonical, 1.1917-1.2267 alt); its adopted screened action
> predicts Newton. On Gaia DR4 the registered pipeline read gamma-hat 1.1375 (sigma 0.0629, +2.19 sigma above Newton) on the
> canonical footing and 1.1575 (sigma 0.0572, +2.75 sigma) on the alt footing: label UNDECIDED. The explainer says what that
> means, why a real boost and hidden companions look alike, and what the post hoc analyses found (information only): the
> excess is roughly constant over 2,000-30,000 AU, already present below 2,000 AU, and larger in lower-mass pairs, in pairs
> with poorer Gaia fit quality and in more distant pairs; counting statistics are not the limit, knowledge of hidden
> companions is. Two readings, a real boost and Newtonian pairs with hidden companions and other contamination, are set out at
> equal strength, each with the clues that do not fit it; neither is preferred. The answer is not in yet.</p><p>Files: the PDF
> (with five charts) and an archive with the README, the Python files (a toy simulation, a simplified gamma estimator that is
> not the registered pipeline, the chart, source, build and audit scripts) and the small data tables with the file and line of
> every number.</p><p>kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.</p>

**Sentence by sentence.**
- The numbers (band, γ̂, σ, z) are right.
- "gamma is the speed ... divided by the speed Newton's gravity predicts" inherits M1.
- "and in more distant pairs" says more than the PDF (M7).
- "knowledge of hidden companions is" is M4.
- The file list omits the publish tooling (M8 / S18).
- **Would a stranger be misled?** About what the record is, no: explainer, toy, UNDECIDED and post hoc are all stated in bold
  up front. About the state of the evidence, mildly: the clue list reads as one-directional for distance (M5, M7), and the
  bookkeeping last line is unexplained (O9).

---

## Fairness (point 2 of the brief)

- **The table as printed.** There are 6 clue rows. Column (a) has "not expected" three times (Clues 2, 4, 5), "partly
  expected" once, a mismatch with the registered form once, and "expected" once. Column (b) has "expected" five times, three
  with a "but", and a conditional once. It never has "not expected".
- **The lean.** A reader comes away leaning toward (b), despite "Neither is preferred".
- **Does the record justify that lean?** Partly. The verdict page's own summary (line 22) leans the same way. Several
  (b)-side items are missing (M6), and so is the registered shell (M5). But the (b) column is also spared its clear misfits:
  TR1's rise and far high-RUWE misfits, HC1's H5, the low power of the RV test (S3), the no-word status of 44 % (S4), and
  DR4PG2's under-reading with companions present (S5).
- **What is not wrong.** Leaning (b) is not wrong on the record. What is wrong is to say "at equal strength, neither is
  preferred" over a table that is lopsided for reasons the reader cannot see.
- **The fix.** The fixes above make both columns carry their "not expected"s. Then keep the closing paragraph, which is
  honest.
- **Post hoc labels.** Every post hoc result in the PDF carries the label, at the section head (section 5 and section 6) or in
  the chart caption. Clue 5's "published note WBD1" is post hoc too, and the WBD1 description says "POST HOC, not blind". That
  label is inherited from section 5's head; acceptable.

---

## Checked and found right

**Registered reading and bands.**
- γ̂, the errors and the distances, from `outcome_map_dr4.out:3-4,10-11`: 1.1375 / 1.1575; σ_fit 0.0475 / 0.0487; σ_b 0.0629 /
  0.0572; +2.19 / +2.75 σ; 0.38 / 0.60 σ below the floor (recomputed: (1.1614 − 1.1375)/0.0629 = 0.38,
  (1.1917 − 1.1575)/0.0572 = 0.60); labels UNDECIDED / UNDECIDED.
- "three sigma" (`outcome_map_dr4.out:2`).
- Footings 9.36e-11 / 1.13e-10 m/s² (ARA5 RESULT.md:24,44; CQ2 SEALED_PREDICTION.md:4).
- Band 1.1614-1.1814 / 1.1917-1.2267 (`ARA3 FROZEN_CRITERIA.md:40`).
- Results DOI 10.5281/zenodo.24763220 described as the registered results (verdict page line 31).

**Sample.**
- 7,416 pairs (`DR4PG1 RESULT.md:29`; `DR4HC1 RESULT.md:37` n 7416).
- "within 250 pc" (verdict page line 31).
- "2,000 to 30,000 AU" (ARA5 frozen bins 2-30 kAU; DR4SX1 title).
- 49,612 pairs and ±0.0083 / ±0.0084 (`DR4PG1 RESULT.md:29`).

**Screened prediction numbers.** The digits are right as copied: 1.985e-05 / 1.789e-05 at 20 kAU (CQ2:19,21), floors
21.682 / 22.849 pc (CQ2:13), 8.1e-6 at 24 pc (C6 README:47). The quantity label is wrong (M2).

**Clues 1-5 numbers.**
- +0.044 = 1.044 − 1 with χ² 5.1, p 0.53 (ARA5:28).
- Seven measured bins and Newton + noise (`DR4NZ1:55-61`, `data/c5_bins.csv`).
- +0.0377 ± 0.0063 at 300-2,000 AU, "every model predicts Newton" (`DR4SX1:15-16`; verdict page line 51-52).
- Mass halves +0.073 ± 0.014 / +0.013 ± 0.012 (`DR4HC1:39`, as measured minus prediction).
- "about 5 %" (`DR4NZ1:19`, verbatim; 4.6 % in r_b, 5.2-6.1 % in γ, lines 16-17).
- RUWE thirds +0.110 ± 0.018 / +0.010 ± 0.015 and the word MIXED with its gloss (`DR4HC1:14-17,35`).
- RV direction (`DR4HC1:72`).
- +0.0741 ± 0.0131 (`DR4FA2:14`; `WBD1.zenodo.json:14`).
- +0.0254 ± 0.0086 per 100 pc over 100-500 pc (`DR4TD2:21`).
- 44 ± 8 % (`WBD1.zenodo.json:14`, words match; the status is S4).

**Section 6.**
- "That bias is five times the statistical error" is verbatim at `DR4PG1 RESULT.md:35`.
- +0.041 = 0.57 × 0.0725 = 0.0413 (arithmetic right; label S1).
- PG1 NO WORD and failed goodness of fit (`DR4PG1:16-23`).
- PG2 +3.12 to +3.58 (`DR4PG2:74`).
- −0.19 to −0.30 (`DR4PG2:69`).
- 6-20 % low: 0.943, 0.925, 0.842, 0.802 give 5.7, 7.5, 15.8, 19.8 % (`DR4PG2:48,50`).
- PG2 NO WORD, no data run (`DR4PG2:17-23`).

**Charts against the data tables.** `data/*.csv` equals the source lines for Charts 1, 3, 4 and 5 (every row checked).

**Notes cited.** Published-note DOIs 24808043, 24798824 (verdict page lines 57-58) and 24848142 (`WBD1_record.json:4`).

**DR4PG1's no-word values.** The two no-word γ values (1.1065, 1.1071), and its A_BL and ladder values, appear nowhere in the
PDF text, the kit, the TeX, the description or the archive. A grep found only coincidental digits inside toy CSV rows.

**Wording.**
- No "confirms", "supports", "rules out", "proves", "favours" or "closes" in the TeX, PDF, README, description or scripts.
- The theory is never called derived or closed.
- κ = 1/2 is FITTED (page 1, section 2, licence line).
- Footings are never pooled (every table and chart has separate rows).
- No particle and no "dark matter" anywhere.
- No home path, e-mail address, account name or repository web address in the kit or the archive members. The only URLs are
  ESA's in the acknowledgement and the git-lfs spec string in `GEX1_publish.py`.

**Python as an outsider.**
- **Setup.** Unzipped into a new empty directory and run with `python3 -I -B` (Python 3.13.9, numpy 1.26.4, matplotlib
  3.10.8), with nothing else from the repository.
- `gamma_toy.py`: prints "KNOWN ANSWERS: ALL PASS" with 1.0029 ± 0.0049, 1.1643 ± 0.0063, 1.1198 ± 0.0056. These match the
  PDF's 1.003 ± 0.005, 1.164 ± 0.006, 1.120 ± 0.006.
- `gamma_from_pairs.py --check`: prints "CHECK: ALL PASS" with 1.0056 / 1.1674 / 1.1229.
- `gamma_from_pairs.py data/toy_pairs_boost.csv`: prints seven bins and all (1.1674 ± 0.0061), and writes
  `work/gamma_bins_toy_pairs_boost.csv`.
- `gex1_charts.py`: writes C1-C5.
- All needed only numpy and matplotlib. They wrote only inside their folder: `data/`, `charts/`, `work/` and two `.out`
  files.
- Every toy CSV and `.out` is byte-identical to the kit's. The PNGs are identical. The PDFs differ only in CreationDate (S15).

**Physics of the scripts.**
- V_AU = 29.7847 km/s = √(GM☉/AU).
- K_PM = 4.74047 km/s per (mas/yr · kpc).
- s[AU] = θ[″] · 1000 / ϖ[mas].
- v = 4.74047 · μ[mas/yr] / ϖ[mas].
- The Kepler velocity components and thermal eccentricity f(e) = 2e.
- Uniform random rotations from unit quaternions. `gamma_from_pairs.py` uses the same matrix rows as the toy.
- Volume-uniform distances.
- Write-out units in `write_pairs`.
- The estimator (median ratio over a Newtonian reference median) recovers a uniform planted boost exactly by construction,
  which is consistent with the toy's truth.
- The reference's independence from mass and separation holds for log-uniform orbit sizes over the ranges used.
- The bootstrap resamples pairs with replacement.

**README sketch.** Clearly marked NOT RUN, with a schema caveat.

**Publish gates.** `GEX1_publish.py` against `closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_publish.py`, by diff:
- the same decision gate (dated name in `closure_2026_12_05/`, the exact line once, the same NEGATE pattern, dated not before
  the kit, committed by itself, every touching commit alone, added after the kit's last commit);
- receipt (run once);
- BUILD FINAL with md5s (match the current PDF and zip: bfbb9b2e..., de853d18...);
- the audit re-run must print AUDIT: PASS;
- committed-at-HEAD checks;
- manifest sha256 checks (match);
- NEW standalone record with three related DOIs.
- The token is read only inside publish(), after all gates.
- Changes from GLN1: the line, the folder, a third DOI, and a per-file archive check (stricter).
- None of these can pass by accident, except that a decision file an agent writes passes (the README says so; O1).

**Refusal test.** It contacts nothing and reads no token (sockets replaced before import; audit hook and open guard).

---

## Not checked

- The PDF's Gaia acknowledgement text against ESA's required wording. It was checked only against WBD1's TeX, where it
  matches.
- Whether the band's upper ends were registered before the data in Amendment 10 itself (O6). They were read only as ARA3
  quotes them.
- `gex1_sources.py`, `gex1_build.py` and `gex1_audit.py` line by line. Their outputs were checked independently instead, and
  the audit's claims were not relied on.
- The audit's twin run.
- The interior of the DR4 lanes' computations. Their RESULT words and numbers were read; nothing was recomputed.
- Lanes not named above among the ~45 DR4 lane folders: only their word lines were sampled (CS1, ASX1, BT1, BF1, JM1, TR1,
  FA1, TD1, KN1, NF1, OF1, RV1, PMA1, EC1, ZX1, RC1).
- The companion-model lane `DR4PG3` and the epoch-astrometry folder: not opened, by instruction.
- Colour-blind safety of the chart palettes. Blue / orange and black / purple / green were judged distinguishable by eye
  only.
- The TeX build itself (tectonic was not re-run).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
