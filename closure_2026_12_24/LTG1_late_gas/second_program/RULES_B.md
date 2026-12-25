# LTG1, second program: rules and lines

Written 2026-12-24 from `FROZEN_CRITERIA.md` and the stores alone. The first program, its outputs and its reading were not opened. Fixed and hashed in `SEAL.json` before this program set any measured speed beside colour; `ltg1b.py read` stops unless the hashes fit.

Known beforehand, from the criteria page: the first program's four-slope number, its lines, its forecast (-0.053), and that line widths show a colour slope of +0.11 beside gas share. So this program is blind to the reading of these discs, not to the plan.

## Question
Do gas-rich discs turn slowly at their edge because their gas came late (T = 2 billion years), so that the calm charge has not gathered round it yet?

## Measure
288 discs. Miss = log speed measured less the law on listed ordinary matter, at the last ring and inside (mean of rings from one disc length to half the last radius; 259 discs have such rings). Fit, discs weighted by their own error, discs beyond 2 errors held back:

miss = own level per survey + mass + mass squared + gas share + (g - r)

Usual gas share: own cubic in ordinary mass through the 8,523 discs. Rate link: log(birth rate / star mass) = -9.49 - 2.10 (g - r - 0.5), scatter 0.18.

**Forecast fit.** The same fit at edge and inside together, with the full late-gas forecast of each disc (T = 2, from its listed masses and colour) in place of colour, one strength for both places. A made-up world without age gives +0.2 to +0.5 here, not 0, because of errors in the listed masses.

**Main number A** joins the four slopes and the forecast fit. Weights from made-up skies only: least spread over noise and over the ways in which a world without age can differ. 0 = a gas-share trend without age. **1 = a jump at T = 2 just strong enough to make the wanted trend (-0.055).** The full jump with the rates' own numbers makes more than the wanted trend in this program's derivation (-0.085) and sits near A = 1.4.

**Second number B** joins the four slopes alone, nearest to the number of the criteria page. In these skies it is too weak to vote against the T = 2 jump that just makes the trend (right word in 1 sky of 3). Shown only.

## Made-up skies
120 per cause and footing (100 for each changed world). The truth behind each listed disc is drawn first, with star mass, gas mass and colour going together, then blurred with the usual errors, then everything is worked out again.
- **No age (10):** the law; full field equation; kinked curve in pull; loss by gas share (following the charge's part of the pull, or the same at every ring); star masses wrong by colour 0.3 dex per mag, both ways; star masses 1.4 times as wrong; two ordinary halo recipes (halo by star mass, plain or with a core).
- **Late (4):** T = 2 with the rates' own numbers; T = 2 just making the trend; T = 3; T = 4 with rates 0.15 dex lower.
- **Shown only:** T = 1; gas late without trace in the stars; T = 2 with a flatter link and gas that jumps 0.2 dex more or less than the rate; star masses made from the same colour (late, and not late); redder discs sitting in heavier ordinary halos.

## Lines and words
No-age line: 95 in 100 skies of every no-age cause lie below it. Late line: 95 in 100 skies of every late cause lie above it. When the real error (400 redraws of the discs) is larger than the spread of a cause's skies, the real error replaces it and both lines move.

| main row | no-age line | late line | right word: trend-making T = 2 / mean of late / mean of no-age / worst no-age |
|---|---|---|---|
| canonical | 0.52 | 0.41 | 92 / 98 / 95 / 88 % |
| alt | 0.53 | 0.42 | 96 / 99 / 96 / 90 % |

- A at or above the higher line: **LATE GAS SHOWS**
- A below the lower line: **NO LATE GAS SEEN**
- between: **CANNOT TELL**
- Gas share alone less than two errors below 0 at the edge: NO TREND TO EXPLAIN is added.

Both footings must agree, else both words are given.

## Rows
Each row has its own skies, weights and lines (`lines_b.json`). Full field equation; last ring out; stars 0.15 dex heavier, lighter; gas 0.15 dex heavier; red stars 0.3 dex per mag heavier, lighter; last ring from 2 disc lengths; above 10^9.5; tilt 45 to 75; no bulge (bulge share up to 0.1); discs with images (their star curves used).
A row votes if skies give the right word in 3 of 4 for the trend-making T = 2 jump and for the no-age causes on average. By that, all vote except "above 10^9.5" on canonical. **FRAGILE** if a voting row gives another word; CANNOT TELL does not count.

## Said beforehand
- **LATE GAS SHOWS would not prove late gas.** Ordinary halos that are heavier round redder discs of one star mass read LATE in 6 to 7 skies of 10.
- **NO LATE GAS SEEN is weaker against a looser link.** With a flatter link and scattered gas jumps, 1 late sky in 4 is read NO LATE GAS SEEN. Gas that left no trace in the stars is read so in 3 of 4: the test cannot see it.
- T = 1 with the rates' own numbers also makes the trend here and is read LATE in 8 of 10.
- Weights and lines come from the same skies; `attack_b.py` checks them on fresh ones.
- No reading here is a win for the law, which asks for no trend at all.

Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
