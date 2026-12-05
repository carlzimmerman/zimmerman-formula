# GEX1 response to the independent review (REVIEW_INDEPENDENT.md, 73cdf43413)

Departure D1 (`DEPARTURES.md`) was committed alone first. Each finding was checked against its cited source before it was
applied. Every new number is read by `gex1_sources.py` (path:line at the pinned commit, in `data/facts.json`) and checked
by `gex1_audit.py`. Section numbers below are the explainer's. Totals: 36 findings; 35 applied (2 of them differently: M6, S13),
1 not applied (O3), each with its reason.

## MUST FIX

| # | status | what was done, and where |
|---|---|---|
| M1 | applied | §1 last paragraph: the pipeline reads γ as the boost a fixed shape reaches at the weakest pulls (DR4PG1 FROZEN_CRITERIA.md: "the asymptotic velocity boost g_inf of the declared shape"); a plain average comes out smaller, and the same shape at γ = 1.137 gives r_b 0.02 to 0.13 in the bins (ARA5 RESULT.md, "What passes the shape"). Chart 1's axis reads "γ (registered pipeline: the boost at the weakest pulls)". The description says the same. |
| M2 | applied | §2: the seal's numbers are named as pull ratios (CQ2 README "relative anomalous acceleration"); the speed values are computed here as sqrt(1 + pull) − 1 = 0.0000099 / 0.0000089 at 20,000 AU; 21.7 / 22.8 pc called the minimum screening length ("at least"), longer gives less (SEALED_PREDICTION.md "Larger L★ lowers it as L★⁻²"); the moving-pair reading "Newton exactly" added; C6's 0.0000081 kept as a speed at 24 pc; bound to 30,000 AU, γ − 1 below 0.000022 (from the seal's 4.450e-05 at 30 kAU). Checked: 1.985e-5 × (21.682/24)² / 2 = 8.10e-6, as the reviewer says. |
| M3 | applied | §5 Clue 1: the registered form only (ara5.out M1 rows, lines 48 / 76): beyond 7,000 AU +0.151 to +0.157 (canonical) and +0.186 to +0.195 (alt); the measured 0.05 to 0.10 is stated for beyond 7,000 AU, with the first two bins +0.0310 and +0.0291. |
| M4 | applied | §6: "So the companion part works on mock skies. The boost part does not yet ... Its fit to the real pairs is untested." Closing line: "Modelling is: both the hidden companions and the shape of the boost itself." Description changed to match. Audit A11 / A12, twins T8 / T9. |
| M5 | applied | §3 "A registered repeat": 13,111 pairs at 250-500 pc, 1.0525 / 1.0450, UNDECIDED on both footings, about 2 sigma above Newton and 1.7 to 2.3 sigma below what the 250 pc value would give (DR4CS1 RESULT.md lines 3-5 and its table); "neither matches nor contradicts". Clue 5 points to it. Audit A11, twin T7. |
| M6 | applied differently | Added Clue 6 (ASX1: 4.7 to 11.2 sigma, brightest third +0.01 ± 0.009; DR4TR1, labelled NO WORD: size +0.091 against +0.086 ± 0.006, nearly flat, too little rise 2.3 sigma, too little in far high-RUWE pairs 5.7 sigma, and in γ the shell above the nearer pairs where the data show the reverse), HC1's H5 (+0.010 ± 0.020) in Clue 5, and a table row. Not quoted: the verdict page's summary sentence "points at the data, not at gravity", because it is a summary judgment, not a clue; its underlying facts (below 2 kAU, star properties) are given as clues. TR1's lines are at RESULT.md:22-29 in the file read (the review cites 131-137). |
| M7 | applied | Description: "... and, at matched acceleration, in pairs farther from us (in gamma the registered repeat at 250-500 pc read lower, also UNDECIDED)"; the repeat is also given with its numbers; M4's clause fixed. Audit A12, twin T8. |
| M8 | applied | The archive now carries `README_FOR_READERS.md` (no deposit status, no owner section; each script that needs the repository says so) and no longer carries `GEX1_publish.py` or `GEX1_publish_refusal_test.py`; the kit README (not archived) keeps the deposit status. Audit A13, twin T10. |

## SHOULD FIX

| # | status | what was done, and where |
|---|---|---|
| S1 | applied | §6: "A = +0.57 on its own scale. By the lane's rule, γ = 1 + 0.0725 A, that is about +0.041 in γ (our conversion, canonical)"; Chart 5A label "(converted from A = +0.57)". |
| S2 | applied | §6: "If each pair's Newtonian behaviour were known exactly from its own mock skies ..."; Chart 5A labels carry 49,612 and 7,416 pairs. |
| S3 | applied | §7 table row 3: the RV test "sees only very fast wobbles in the lower-mass half" (DR4HC1: "so it sees only companions that induce more than about 12 km/s"). |
| S4 | applied | §7 row 6: "a provisional companion model (no word: its check failed) makes 44 ± 8 % of the r_b difference (34 to 63 % across its range)" (DR4TD1 RESULT.md Q1 rows). |
| S5 | applied | §6: "with both a boost and companions 22 to 32 % too low" (DR4PG2: 0.75 / 0.78 / 0.70 / 0.68). |
| S6 | applied | §3 "What UNDECIDED means": the three-sigma lines 1.1887 / 1.1716; the alt reading 0.25 sigma short of the screened line (computed here); one registered robustness check crossed it ((e) SCREENED_EXCLUDED, outcome map line 12); contamination given as a separate point. |
| S7 | applied | §2 "a value inside the band is what the boost would give ... Section 4 shows why the real answer is harder"; §8 "in pairs known to be clean". |
| S8 | applied | §7 reading (b) includes "a different mix of orbit shapes"; DR4SX1's "about 0.12" quoted; docstrings of `gamma_toy.py` and `gamma_from_pairs.py` and the reader's README state the thermal assumption. |
| S9 | applied | Explained: ρ (density of dark energy, as WBD1 writes), c, G, footings (two calibrations of a0), registered, sealed, pipeline, systematics, brown dwarf, lane, NO WORD, Newton + Gaia noise, "same pull and the same kind of star", "one fixed mix of stars", RV, chance alignments, slight boost (the pipeline's shape at γ 1.0725 / 1.0900, from WBD1's TP6 definition) and bare law (the unscreened law); "action" replaced by "theory"; Chart 2 axes "how common" and "speed across the sky". |
| S10 | applied | The four long sentences split (§5 r_b, Clue 1, Clue 4, §8 outcomes). |
| S11 | applied | Chart 3 adds the registered unscreened law, one line per footing (ara5.out M1), with the reviewer's caption. |
| S12 | applied | Chart 5B rows "fitted for: ...", panel C rows "planted: ...", legend below the axis, duplicate labels removed. |
| S13 | applied differently | Chart 4: x limit 0.20, base font 10; the "Newton + Gaia noise" label moved to the top of the dashed line and explained there. |
| S14 | applied | "Run it yourself" reworded: charts redrawn and the toy re-run; `gex1_sources.py` needs a copy of the repository. |
| S15 | applied | Chart PDFs saved with `metadata={"CreationDate": None}`; tectonic run with SOURCE_DATE_EPOCH = 2026-12-05 00:00 UTC. |
| S16 | applied | Toy companions at 10-300 AU, never more than a tenth of the wide orbit; companion fraction lowered to a quarter so the toy's reading stays in the range shown; re-run, numbers updated everywhere. |
| S17 | applied | All recorded outputs (build, audit, twins, refusal test) re-run and committed last. |
| S18 | applied | The reader's README marks `gex1_sources.py`, `gex1_build.py` and `gex1_audit.py` as needing the repository or its TeX set-up. |

## OPTIONAL

| # | status | what was done, and where |
|---|---|---|
| O1 | applied | `GEX1_publish.py`: NEGATE adds "not yet", "cancel", "revoke", "rescind"; AFFIRM requires the line at column 0. Refusal test: four new fixtures (bare "Not yet.", "cancel", "Revoked.", indented line), all refused. |
| O2 | applied | `gamma_toy.py` docstring: the reference median's Monte Carlo error (0.1-0.2 %) is left out, negligible. |
| O3 | not applied | Giving 206,265 AU per parsec would print a number that is not in the record's files; the audit's rule is that every printed number is quoted or a toy number. The sentence keeps "far larger than any binary orbit". |
| O4 | applied | Chart files renamed chart1 to chart5 in reading order; READMEs map them to the brief's ids. |
| O5 | applied | Chart 1 caption and axis say the bars are one total sigma. |
| O6 | applied | The band is now read from the pre-data `prep_2026/gaia_dr4_prep/AMENDMENT10_HASH.txt:3`; the floors are also in facts.json from the outcome map's frozen rows. |
| O7 | applied | Reader's README query adds a magnitude limit, an asynchronous-job note and the extinction correction. |
| O8 | applied | §7 row "fit quality and star properties", reading (b): "in γ the fainter half does not read higher" (DR4NZ1). |
| O9 | applied | Description's last paragraph labelled "Project bookkeeping line". |
| O10 | applied | Clue 3: at the same pull a difference remains, +0.055 ± 0.026 (DR4HC1 H7, seed 7). |

## Not applied, in one list

- O3 (an outside constant would break the audit's quoting rule).
- Part of M6: the verdict page's summary sentence (a summary judgment, not a clue; its facts are given as clues).

## Second look (REVIEW_SECOND_LOOK.md, f11f30fd7e)

Each item checked at its source before it was applied; all five applied.

| # | status | what was done, and where |
|---|---|---|
| B1 | applied | §2: "Out to 30,000 AU, γ − 1 stays below 0.000023". Checked: sqrt(1 + 4.450e-05) − 1 = 0.00002225 (SEALED_PREDICTION.md, canonical row, 30 kAU). `gex1_sources.py` now keeps the speed to 4 significant figures (2.225e-05 / 2.006e-05) and writes a separate bound rounded UP (`seal.bound30.*`); new audit check A14 (the printed bound must exceed the largest value) with twin T12 (0.000022 restored). The description never carried it. |
| S1 | applied | §3: "That is 1.6 to 2.0 sigma above Newton" (DR4CS1 RESULT.md table: +2.00 canonical; +1.63 / +1.77 alt). |
| S2 | applied | Clue 6: "After that population is taken out, the 250 pc γ is still 2.1 to 2.3 sigma above what it predicts"; table row "flat in separation", column (b): "and it leaves the 250 pc γ 2.1 to 2.3 sigma too high" (DR4TR1 RESULT.md: "the 250 pc gamma-hat sits 2.1 / 2.3 sigma above the central population"). |
| S3 | applied | `gex1_build.py` docstring: "Builds the explainer PDF, the metadata and the archive; it uploads nothing." Its metadata "status" field and `gex1_audit.py`'s own headers no longer carry deposit-status words. A13 now scans every archived file; new twin T11 (the old docstring restored in the archived build script). |
| S4 | applied | Clue 6: "(lane DR4TR1, whose own word is NO WORD: three of its checks failed)" (RESULT.md: "Three twins failed as frozen"). |
| note | applied | Kit README: the decision line is shown in a fenced block at the left margin, with "The line must start at the left margin, with no spaces before it". |
| A5 | unchanged | REVIEW_SECOND_LOOK.md does not quote DR4PG1's two no-word values, so A5 keeps its single exception. |

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
