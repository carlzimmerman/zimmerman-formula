**CONFIRMED WITH CORRECTIONS**

NWT12 is right that LIP1's 1.00 rests on a mass shift that does not belong to DESI masses. The true correction is probably larger than NWT12's.
SEVERAL NEEDED follows from the frozen rule on both footings, but "CUT + LEAK, unique" should not be quoted as the cause.

Information only; no gate word moves; G11a stays FAILS. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Blind step: `BLIND_NOTES.md`
(680fea31ea, alone, before NWT12 was opened; the brief had already told me its headline numbers).

## The ratio I would quote (data / form B, 0.5 to 1.1 Mpc, Li et al.'s 1-Mpc sample)

| | canonical | alt |
|---|---|---|
| LIP1 as published | 1.004 +- 0.089 | 0.994 +- 0.088 |
| NWT12 | 1.12 +- 0.10 | 1.11 +- 0.10 |
| **this review: DESI masses put directly on GAMA's scale, early types +0.15 dex** | **1.20 +- 0.11** | **1.19 +- 0.11** |
| range from the mass scale alone, early +0.15 kept | 1.12 to 1.32 | 1.11 to 1.31 |
| if the early-type +0.15 is dropped (an assumption, not a measurement) | 1.45 +- 0.13 | 1.44 +- 0.13 |

1.20 is the middle of two ways to treat the gas (1.206 with LIP1's line, 1.188 with NWT12's). It is 1.8 sigma above 1. Chi-square on 15 bins rises from 27.0 / 19.7
to about 50 / 39 (p about 2e-5 / 1e-3). The sample no longer shows form B fitting; it shows a milder form of the KiDS excess (1.53 / 1.52).

**LIP1's word does not change: SPLIT on both footings,** at NWT12's shift and at mine (`check_sets.out`, part 1). The reason does change: the absolute
chi-square now fails and the shape form improves. Canonical turns to FAILS once the total shift goes below about -0.06 dex (mine is -0.01, NWT12's +0.028).
Alt stays SPLIT down to -0.063.

## Corrections

1. **The 0.067 dex was measured on the wrong galaxies** (`RESULT.md:38`, `:70-71`; `nwt12_grade.py:35`; `CANDIDATES.md`, row MASS). It is GPC1's median for
   *KiDS's* isolated lenses. I reproduce it there (-0.069), but on the lenses LIP1 uses it is **-0.157** (15,342 matches; quiescent -0.11, star-forming -0.21).
   A likely reason is that the half-mass veto favours galaxies whose DESI mass is scattered high. EMR1's +0.095 does not
   transfer either: on LIP1's lenses GAMA minus KiDS is +0.17. The two errors partly cancel. Matching LIP1's lenses straight to GAMA avoids both:
   GAMA minus DESI = **-0.010 +- 0.003** (4,860 matches; +0.023 on the 1,924 that are also in KiDS). So the +0.095 should be about zero, not +0.028.
2. **A result was left out of RESULT.md.** NWT12's own run with the offset taken by mass bin gives 1.21 +- 0.11 / 1.20 +- 0.11, chi-square 47.9 / 37.5
   (`nwt12_posthoc.out:14`, `:37`). Only the constant-offset 1.12 / 1.11 is reported (`RESULT.md:73`). The larger one agrees with this review.
3. **"The same sign in all eight mass bins, so isolation does not make it"** (`RESULT.md:71-72`) is true of the sign, not of the size: the offset runs from -0.04 to
   -0.24 with mass, and is twice as large on the veto lenses as on KiDS's own.
4. **The repaired mass is an error fixed, not an optional cause.** NWT12 lets sets go without MASS, and its headline set does (`RESULT.md:59`). With MASS always on,
   CUT + LEAK is no longer the smallest set: LEAK + COV and MIX + LEAK carry in its place (p 0.01 to 0.05), and neither needs CUT. "Unique" (`RESULT.md:59`)
   and the plain-words sentence built on it (`RESULT.md:14-17`) should go. What survives: no single cause carries, with or without the repair.
5. **How much the word is worth.** I swapped the real gap for random gaps of the same size (200 per case, canonical). With both outer groups
   positive, some set carries in 58 % of cases; with the inner groups also quiet, as here, in 86 %, and a set of two in 43 %. So SEVERAL NEEDED mostly
   says "thirteen switches are flexible". The p 0.066 / 0.088 is the best of 77 allowed pairs and is not a significance. 1,351 / 1,460 of 6,143 combinations carry, and they
   share switches, so that count is no support either.
6. **LEAK.** Its size does come from data outside form B and outside the KiDS profile (Li et al.'s published redshift-injection test), so it is not tuned to
   the gap. It is *not* independent of sample S: same team, shear and sky, and NWT12 says that correlation is not modelled. Two stored tests speak
   against its size (2.5 and 3 sigma), one speaks for it. Its own error bar does part of the work: with the shift alone CUT + LEAK fails (p 0.003 / 0.007).
7. **Without LEAK and without the changed covariance** the four-switch sets (`RESULT.md:74`) hold at NWT12's 0.067. At 0.105 canonical needs six
   (p 0.010, on the line) and alt five (p 0.011), and the measured corrections alone do not carry on either footing (none of 16). There the honest word is
   close to REAL CONFLICT. I do not change the frozen word.
8. **Early-type +0.15: may stay.** It is an assumed heavier star mix on top of a Chabrier scale; DESI's masses are Chabrier, and DESI's quiescent lenses sit
   +0.017 from GAMA, so nothing is counted twice. DESI's QUIESCENT flag is stricter than the u - r > 2 rule EMR1 used (52 against 62 % of the same lenses);
   the looser rule lowers the ratio by 0.02. RESULT.md should say the ratio rests on this assumption.
9. **Double counting: none of size.** The gas is recomputed after the shift in NWT12 and scaled with it in LIP1 (0.02 in the ratio). The 5.41 halo and the
   host term follow the shifted mass once.
10. **A nominal unit question, open since REFCHK1:** FastSpecFit states its masses for h = 1. The column was never converted (+0.310 dex). The GAMA match shows the unconverted
    numbers already sit on GAMA's h = 0.7 scale, so they must not be converted here; with it the ratio would be 0.83 / 0.82.

## Who inherits LIP1's masses or its 1.00 (nothing edited)

- **LIP4, the lane word is at risk.** `LIP4_RESULT.md:11`, `:39-40`, `:67`. Its LCDM line is matched by number density, so a constant shift does not move it (chi-square 49.0; variant
  LMv1 41.2). Against form B at about 50 / 39 the margin is about 0 canonical and +10 alt, and +2.5 or less for LMv1; the rule needs +9 on every variant. The word would become
  **NOT SEPARATED on both footings**. At NWT12's shift (37.6 / 27.9) it is NOT SEPARATED canonical and stays on alt.
- **LIP3.** `LIP3_RESULT.md:12`, `:36-37`, `:55`, `:85-86`. By its own rule the word stays (113 and 89 against 50 / 39), but its face-value variant LMf (44.4) no longer
  clears +9, so the word becomes FRAGILE, and "every variant >= +17" (`:55`) is no longer true.
- **LIP2.** `LIP2_RESULT.md:28-29`, `:72`, `:78`, `:113`; `lip2.py:130` (line L0 carries +0.095). The main line's 674 is far off either way; the capped comparison (+7.0 canonical)
  would turn against form B.
- **LSI1.** `lsi1_lenses.py:107` with `lsi1_grade.py:53`: DESI masses through CENTRAL, the same error. NOT EVALUABLE already.
- **README.md**, G11a paragraph (search "1.004"; the line moves as others edit). Public text "1.004 / 0.994 with nothing fitted". It needs the correction.
- **WIN1** `WINS_AND_PUBLISHING.md:40` (rightly says to wait for NWT12). **DR4_OVERLOOKED_REVIEW** `:148`, `:159` ("the one data region where the framework's number is 1.004").
- **PRX1 addendum A3** `:27` (its registered chain is lip1.py *unchanged*, so a future D11a-S grade on DESI masses would repeat the error: Carl's call) and `:48`.
  **CARLS_DECISION_2026-12-16_G11A** `:4`.
- **NWT9** `RESULT.md:95`, **NWT9R** `REVIEW.md:63`, **AMENDMENT_NWT8_17_A1.md:21**: "the other sample softens this" gets weaker.
- **RHOC2/G11a** `RESULT.md:80`: word SPLIT stands, the sigmas move.
- **deepseek_push** G11A2 `RESULT.md:69`, `:83`, `:101`; MONKEY_V12 `:31`. **astra_63_push** `day16/REVIEW.md:14`, `day16/lensing/README.md:17-18`.
- OCR lanes: no use found. No paper .tex file in the repo was found to quote LIP1 or Li et al.'s lenses.

## Not checked

- Li et al.'s own lens masses (not published). The population is LIP1's rebuild.
- The SPARC scale directly. A second-hand route through a record note gives about 1.5; I do not rely on it.
- GAMA masses against truth. GAMA is the target only because CENTRAL is defined on it. GAMA G09 and G23 only; two small fields.
- The random-gap test is on canonical, uses each set's measured step added to the planted gap, and has 200 draws per case.
- LIP3 and LIP4 were not re-run: I compared their stored chi-squares with form B's new ones.
- NWT12's model tables, LCDM columns, MUTATE runs and Lean file; KSY1, KSI1, KSI2 and RAW11 numbers were taken as stored.
- Published DOIs outside the repo's .tex files.

Scripts: `blind_scale.py`, `blind_ratio.py`, `check_offset.py`, `check_sets.py` (the last needs NWT12's local cache), each with its `.out`.
