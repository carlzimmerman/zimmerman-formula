NOT READY: 1 blocking item (B1, a one-number text fix in section 2 of the PDF; rebuild after it).

# GEX1 second look (2026-12-05), after revision ad742471fc / 1f5f79ca1e / e840b0dd5f

Read against `REVIEW_RESPONSE.md`. The rendered 8-page PDF was converted to PNG and read (pdftotext and the page images). The
Zenodo description was read from `GEX1_zenodo_metadata.json`. Every source was read with `git show origin/main:<path>`, and
the new pin 30443f2357 is on origin/main. The new archive was run in a fresh empty scratch directory. `GEX1_publish.py` was
read as a diff only and never run. No network was used and no token was looked for. This file changes no kit file.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Blocking

**B1. A bound in section 2 is false by its own arithmetic (PDF page 2).**
- **The sentence.** "Out to 30,000 AU, γ − 1 stays below 0.000022".
- **The source.** The seal's largest pull ratio is 4.450e-05, canonical, at 30 kAU (`cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md:19`).
- **The arithmetic.** In speed that is sqrt(1 + 4.450e-05) − 1 = 0.00002225, which is above 0.000022. The alt value is
  0.0000201.
- **Replacement.** "Out to 30,000 AU, γ − 1 stays below 0.000023: Newton, for any measurement Gaia can make."
- **Also.** If `data/facts.json` or the audit carries 0.000022 as a computed form, update it there too.

## 1. The eight MUST FIX

| # | verdict | new text (PDF; description where relevant) |
|---|---|---|
| M1 | RESOLVED | PDF §1: "The project's pipeline (its fixed measuring method) reads γ more carefully. It assumes a fixed shape for how a boost would switch on ... It reports the boost that shape reaches for the weakest pulls. A plain average over all pairs therefore comes out smaller than γ − 1". Chart 1 axis: "γ (registered pipeline: the boost at the weakest pulls)". Description: "The registered pipeline reports gamma as the boost a fixed shape reaches at the weakest pulls." |
| M2 | RESOLVED, except B1 | "At 20,000 AU the pull is stronger than Newton's by 0.00001985 (canonical) or 0.00001789 (alt). In speed that is about half as much: γ − 1 ≈ 0.0000099 or 0.0000089. A longer screening length gives less ... For a moving pair the sealed reading is Newton exactly." The arithmetic checks: sqrt(1 + 1.985e-5) − 1 = 9.92e-6; sqrt(1 + 1.789e-5) − 1 = 8.94e-6. "at least 21.7 pc" matches the L★ floor (SEALED_PREDICTION.md:13). The moving-pair reading matches line 15. The description says "predicts Newton", which is consistent. |
| M3 | RESOLVED | "Beyond 7,000 AU it predicts +0.151 to +0.157 (canonical) and +0.186 to +0.195 (alt). There the measured bins sit at 0.05 to 0.10; the first two bins read +0.0310 and +0.0291". This equals `ara5.out:48,76` (bins 4-7) and `DR4NZ1 RESULT.md:55-56`. |
| M4 | RESOLVED | PDF: "So the companion part works on mock skies. The boost part does not yet ... Its fit to the real pairs is untested." and "Modelling is: both the hidden companions and the shape of the boost itself." Description: "modelling the hidden companions and the boost's shape is: a per-pair companion model works on mock skies, the boost step still reads low, and its fit to real pairs is untested." Both match `DR4PG2 RESULT.md:47,58-59`. |
| M5 | RESOLVED | PDF §3: "The project also registered a repeat on 13,111 different pairs, at 250 to 500 pc. They read γ = 1.0525 (canonical) and 1.0450 (alt): again UNDECIDED on both footings. That is about 2 sigma above Newton, and 1.7 to 2.3 sigma below what the 250 pc value would give there." Description: "A registered repeat on 13,111 pairs at 250-500 pc read 1.0525 / 1.0450, also UNDECIDED." The values match `DR4CS1 RESULT.md:3-5,14-15`. "About 2 sigma" is a little generous for alt (+1.63 / +1.77); see S1. |
| M6 | RESOLVED DIFFERENTLY: acceptable | Clue 6 gives ASX1's "4.7 to 11.2 sigma", "+0.01 ± 0.009" and DR4TR1's size, flatness and both misfits, labelled NO WORD. Clue 5 gives H5. A table row was added. The builder did not quote the verdict page's summary sentence. That is acceptable: it is a judgment, and the facts it rests on are now shown. Quoting a lean would also sit badly beside "neither is preferred". One balancing TR1 fact is still left out (S2). |
| M7 | RESOLVED | "... and, at matched acceleration, in pairs farther from us (in gamma the registered repeat at 250-500 pc read lower, also UNDECIDED)." It no longer says more than the PDF. |
| M8 | RESOLVED | The archive carries `README_FOR_READERS.md` and no longer carries the publish script or its refusal test (20 members). The reader's README says nothing that becomes false after a deposit: no draft or upload status, no owner section, and the three repository-bound scripts are marked. One small remnant remains (S3). |

**S13 applied differently: acceptable.** Chart 4's x-limit is now 0.20 and "+0.110 ± 0.018" sits inside the axes. The Newton
label is at the top of the dashed line and explained there: "Newton + Gaia noise (Newtonian mock pairs with Gaia's errors)".
It reads cleanly on page 5.

## 2. New numbers and claims, checked at source

- **Screened-prediction speeds**, 0.0000099 / 0.0000089 (computed here): right; see M2.
- **The three-sigma lines**, 1.1887 / 1.1716: right (`outcome_map_dr4.out:4,11`).
  - "within 0.25 sigma of the first line": (1.1716 − 1.1575)/0.0572 = 0.246, right.
  - "It would have excluded the boost three sigma below the band": 1.1614 − 3 × 0.0629 = 0.9727, which is the map's
    law-first line. Right.
  - "One of the registered robustness checks did cross it there": `[alt] robustness (A3.2): ... (e) SCREENED_EXCLUDED`
    (`outcome_map_dr4.out:12`). Right.
- **The registered repeat**: right (M5).
- **ASX1**, "4.7 to 11.2 sigma", "(faintness, colour, RUWE, excess noise)", "+0.01 ± 0.009": right. Sources are verdict page
  lines 53-54 and `ASX1 RESULT.md` tests 2 / 2b.
- **DR4TR1**, all from `RESULT.md:21-29`:
  - +0.091 against +0.086 ± 0.006, nearly flat;
  - too little rise, 2.3 sigma;
  - far high-RUWE pairs, 5.7 sigma;
  - table row 2: "+0.069 against +0.046";
  - "in γ it puts the 250-500 pc pairs above the nearer ones; the data show the reverse" (+0.107 vs +0.034 predicted;
    +0.066 vs +0.131 measured).

  All right. The label "NO WORD: one of its checks failed" understates the source, which says "Three twins failed as frozen";
  see S4.
- **DR4HC1 H5**, +0.010 ± 0.020: right (`DR4HC1 RESULT.md:38`). The H7 number in Clue 3, +0.055 ± 0.026, is right (line 40).
- **"(34 to 63 % across its range)"** and "no word: its check failed": right (`DR4TD1 RESULT.md:174-175`).
- **"the same shape at γ = 1.137 gives an average excess of only 0.02 to 0.13 in the separation bins"**: right.
  - `ara5.out:71`: M5_MG_1.137 gives +0.021 ... +0.125.
  - ARA5 RESULT.md:68 gives "(r_b 0.02-0.13)" for 1.137 or 1.09.
  - The sentence correctly names 1.137 alone.
- **The band from `prep_2026/gaia_dr4_prep/AMENDMENT10_HASH.txt:3`**: "COMPUTED BAND: canonical 1.1614-1.1814 / alt
  1.1917-1.2267", dated 2026-08-13. The last commit touching the file, 40ca6ad7ff, is from 2026-08-13, which is pre-data.
  Right.
- **"slight boost" at γ 1.0725 / 1.0900**: right (`DR4JM1 RESULT.md:106`, "TP6 (declared shape, gamma-hat 1.0725 / 1.09)").
- **"ρ is the density of dark energy"**: as WBD1 writes it (`WBD1_wide_binary_distance_2026.tex:131`, "from the dark-energy
  density").
- **"Flat instead of thermal orbit shapes moves r_b by about 0.12"**: right (`DR4SX1 RESULT.md:156`).
- **"in γ the fainter half does not read higher"**: right (`DR4NZ1 RESULT.md:87-88`).
- **PG2 "22 to 32 % too low"**: right (0.78 → 22 %, 0.68 → 32 %; `DR4PG2 RESULT.md:55-56`).
- **"+0.041 ... (our conversion, canonical)"**: right and now labelled.

## 3. Fairness

**The table now.**
- Column (a) has "not expected" in four rows (2, 4/6, 5, and the registered form in row 1) and "partly expected" in one.
- Column (b) has "expected" in every row, each with a stated "but". It has "not expected" once (distance, in γ).
- Both columns now visibly carry misfits, and the closing paragraph ("Each reading has clues that do not fit it") is true of
  the page.

**The lean.**
- A reader still leans mildly toward (b).
- The record's own summary leans the same way (verdict page line 22), so the lean is justified.
- The PDF does not push it.

**One fact the record holds against (b) is still missing** (S2). After DR4TR1's companion population is taken out, the
250 pc γ is still 2.1 / 2.3 sigma above it, a residual of +0.097 / +0.110 (`DR4TR1 RESULT.md:29-32`). It belongs beside the
clues already quoted from the same file. Not blocking, but recommended before deposit.

## 4. Layout and terms

- **Page 1** still defines γ (speed seen / speed Newton predicts, plus the pipeline note) and still says "The registered Gaia
  DR4 wide-binary label is UNDECIDED on both footings".
- **Terms.** Every term flagged in the first review is now explained: lane, NO WORD, Newton + Gaia noise, ρ / c / G, footing,
  registered, sealed, systematics, brown dwarf, RV, chance alignments, slight boost, bare law. "Action" no longer appears.
- **Charts.**
  - Chart 3's legend and right-hand labels are legible.
  - Chart 5's legend sits between panels B and C, close to C's title but readable.
- **Page 6 is half empty** because the table floats to page 7. This is cosmetic and optional.

## 5. Archive run as an outsider

- **Setup.** `GEX1_archive_2026.zip` was unzipped into a new empty directory and run with `python3 -I -B`.
- **`gamma_toy.py`.** "KNOWN ANSWERS: ALL PASS": newton 1.0029 ± 0.0049, boost 1.1643 ± 0.0063, companions 1.1306 ± 0.0049
  (5,020 pairs hide a companion). These equal the PDF's 1.003 ± 0.005, 1.164 ± 0.006 and 1.131 ± 0.005, and Chart 2's
  legend.
- **`gamma_from_pairs.py --check`.** "CHECK: ALL PASS" (1.0056 / 1.1674 / 1.1336).
- **`gex1_charts.py`.** Writes chart1-chart5. All five PDFs, all five PNGs and `toy_summary.csv` are byte-identical to the
  kit's, so S15 is fixed.
- **Archive scan.** No home path, e-mail address or repository address in the archive. The only "token" strings are in
  audit and build comments.

## 6. Publish-script diff (read only)

- The only change is two regular expressions.
- **AFFIRM** now requires the line at column 0, with an optional "- " or "* ".
- **NEGATE** adds `\bnot yet\b|\bcancel|\brevoke|\brescind`.
- **Effect.** Both changes only add refusals, so no gate got weaker. Every other gate is byte-unchanged.
- **One practical note.** The kit README shows the decision line inside an indented code block (README.md:53) and asks for it
  "starting at the beginning of a line". A copy that keeps the indentation will be refused. That is safe, but worth telling
  the owner.

## Not blocking (recommended)

**S1. Section 3 sigma range.**
- **Replace** "That is about 2 sigma above Newton"
- **with** "That is 1.6 to 2.0 sigma above Newton".
- **Source.** `DR4CS1 RESULT.md:14-15`: +2.00 canonical; +1.63 / +1.77 alt.

**S2. Clue 6, after "the data show the reverse".**
- **Add:** "After that population is taken out, the 250 pc γ is still 2.1 to 2.3 sigma above what it predicts."
- **Table row 2, column (b).** Append "; and it leaves the 250 pc γ 2.1 to 2.3 sigma too high".
- **Source.** `DR4TR1 RESULT.md:29-32`.

**S3. Archived `gex1_build.py` docstring.**
- **The problem.** Line 4 says "DRAFT, NOT PUBLISHED". It will read stale inside the deposited archive.
- **Replace** with "Builds the explainer PDF, the metadata and the archive; it uploads nothing."

**S4. Clue 6 label.**
- **Replace** "(lane DR4TR1, whose own word is NO WORD: one of its checks failed)"
- **with** "(lane DR4TR1, whose own word is NO WORD: three of its checks failed)".
- **Source.** `DR4TR1 RESULT.md`, "Three twins failed as frozen".

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
