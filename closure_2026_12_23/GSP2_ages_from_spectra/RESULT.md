# GSP2 result: is gas share a passenger of a disc's age? CANNOT TELL, by the frozen rules, on canonical and on alt

2026-12-23. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. The law is tested on ordinary matter ALONE. Rules: `FROZEN_CRITERIA.md`, `ADDENDUM_A1.md`, both committed before any age was fetched. Second program, blind: `second_program/REPORT.md`.

## Words

| | first program | second, blind | **lane** |
|---|---|---|---|
| is gas share a passenger of age? | AGE TAKES A PART, FRAGILE (rows 1, 3) | **CANNOT TELL**: control 2 failed on FASHI, 30 of 40 where 34 are asked | **CANNOT TELL** |
| can star masses do it? | STAR MASSES COULD DO IT, FRAGILE (row 8) | the same, no row changes it | **STAR MASSES COULD DO IT**, FRAGILE |

The same on both footings. Without the failed control the blind word is AGE TAKES A PART too. The rules do not say plainly which words control 2 bars. Both programs had fixed the same strict reading before any real speed was read, so it stands. When the two differ, the milder word counts (section 11).

## What was measured

Both programs find the same slopes before false trends are taken off (age +0.193 on FASHI in both). **Use the blind program's numbers. The first program's are wrong**, see below. Speed in dex per tenfold gas over stars; age in dex per unit of Dn4000; full errors, for age without the entry the addendum took out.

| canonical | discs | gas share beside size | beside size and age | taken by age | age's own slope |
|---|---|---|---|---|---|
| FASHI | 4,628 | -0.053 +- 0.021 | -0.030 +- 0.024 | 0.43 (0.34 to 0.52) | +0.138 +- 0.010 |
| ALFALFA | 1,921 | -0.076 +- 0.021 | -0.056 +- 0.027 | 0.27 (0.20 to 0.35) | +0.101 +- 0.010 |
| measured curves, no word | 94 | -0.037 +- 0.029 | +0.003 +- 0.036 | | +0.167 +- 0.069 |

Alt: 0.43 and 0.26 taken, age +0.141 and +0.102.

- **Discs with an older middle turn faster** at the same ordinary mass, size and gas share: about 7 per cent (FASHI) and 5 per cent (ALFALFA) for one usual step in age.
- **Age takes about a quarter to a half of the gas-share trend away, not all of it.** One full error of calibration alone moves that share from about 0 to 0.8.
- **Age still matters with colour in the fit** (+0.142, +0.084), and colour beside age has almost nothing left (-0.017, +0.037). Star masses that are wrong by colour cannot do this.
- **Halos in place of the law leave the age slope there too** (+0.05 to +0.13). It favours neither side.

## The first program's fault, found by the blind one

False trends are what the fit shows when the law is true. The first program drew the true star masses behind the listed ones without looking at age. But of two discs with one listed mass, the older one is more often the truly heavier one, and so the faster. That alone gives age a slope of about +0.05. The first program took off nothing for it and reported +0.194 and +0.147, and 0.65 and 0.43 taken by age. Put right in its own code it gives +0.141 and +0.103 (`gsp2_false_trend.py`), as the blind program has it. Its passed controls did not see this, because they were made the same way.

**GSP1 had the same fault.** Beside size and colour the gas effect is -7.5 per cent per tenfold on FASHI and -10.3 on ALFALFA, where its page said -5.4 and -7.3; colour's own slope on FASHI is +0.117, not +0.188 (`gsp2_gsp1_corrected.py`). A note stands on that page. Its lead is weaker, not gone. Its measured curves were not done again.

## What could change it (after the fact)

1. **Random star-mass errors.** The rules take 0.12 dex. At 0.16 the slopes fall to +0.096 and +0.070; at 0.20 to +0.053 and +0.025, and both samples read CANNOT TELL. Counting this, age stands about 4.2 and 3.3 errors from zero, not 13 and 10.
2. **Line shape.** With W20 in place of W50 on FASHI age's slope falls to +0.092: about a third may come from old middles that widen the line. The measured curves are free of this and agree, but are rough.
3. **Old stars heavier at one colour.** To remove age's slope with colour in the fit, star mass per light must rise by 0.68 (FASHI) or 0.42 (ALFALFA) dex per unit of Dn4000. DESI's fitted star masses give -0.31 to +0.22, by which galaxies are taken and what is held (`gsp2_after2.out`, `second_program/attack_need.out`). So this looks too small, but those masses come from models.
4. **The other clock.** H-delta (row 1) takes far less away. Its errors are large, and to our knowledge this column is not cleaned of the emission of young stars.
5. **Control 4:** with red stars heavier and the law true, the word AGE TAKES A PART comes in 39 of 40 made-up samples of either survey in the blind program (40 and 28 in the first). That word never showed a history by itself.

## What it means

- GSP1's reading, gas share as a passenger of history, is **neither shown nor excluded**.
- The law on ordinary matter alone gains nothing: it expects no trend with age either.
- GSH1's words are untouched.
- More discs of this kind will not decide it: chance is already small. What is missing is star masses good to well below 0.1 dex and ages of whole discs, not of their middles. This lane is closed.

## Files

`gsp2_fetch.py`, `gsp2.py` with its `.out` and `.json` files (first program, kept as run), `gsp2_after.py`, `gsp2_after2.py` (first program's false trends, so read their slopes as too high), `gsp2_false_trend.py`, `gsp2_gsp1_corrected.py`, `DEPARTURES.md`, `second_program/`. Ages: SDSS DR17, galSpecInfo and galSpecIndx (Brinchmann et al. 2004; Kauffmann et al. 2003; Tremonti et al. 2004).
