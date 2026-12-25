# LTG1 result: gas-rich discs are not slow because their gas came late. NO LATE GAS SEEN, both footings, two programs

2026-12-24. TEST lane, ideas 151, 152, 155, 182, 191, 192 and 193 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its row 6). Rules, program and lines from made-up skies committed before the reading (3fecf27692). A second program was written blind to the first (`second_program/`). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Pairs are canonical / alt, never pooled.

## The idea and how it was tried
The calm charge needs time to gather round new mass. If much of the gas in gas-rich discs fell in within the last 2 billion years (a fall from 100 kpc takes that long), the charge does not answer to it yet, and those discs turn slowly at the edge.

**On paper first.** Stars are born from gas, so star ages limit how much gas can be late. Slope on gas share at the edge that late gas makes, wanted -0.055:

| history of gas and star birth | star masses 0.3 dex lighter than ours (the birth rates' own) | our star masses |
|---|---|---|
| one jump, 2 billion years ago | **-0.053** (second program -0.100) | -0.018 (-0.040) |
| smooth, charge 2 billion years late | -0.016 (-0.027) | -0.005 (-0.012) |
| smooth, 4 to 5 billion years late | -0.03 to -0.04 (-0.05 to -0.06) | -0.01 (-0.02 to -0.03) |

So late gas can make the trend with nothing fitted, if star masses are light and gas jumped, or if the charge is some 5 billion years late. Any such history demands that **discs with younger stars be slower at the edge, less so inside**. That was tested on 288 measured curves, with whole-disc colour as the clock.

## Lane word: NO LATE GAS SEEN (both programs, both footings)
A = 0: a gas-share trend without star age. A = 1: the full late gas of 2 billion years.

| 288 discs | A seen | lines: none below / shows above | word |
|---|---|---|---|
| first program | **-0.28 +- 0.46 / -0.21 +- 0.43** | 0.10 and 1.21 / 0.16 and 1.14 | NO LATE GAS SEEN |
| second program (own fit, histories, skies and number; its 1 = a jump that just makes the trend) | **-0.36 +- 0.45 / -0.26 +- 0.41** | 0.26 and 0.85 / 0.33 and 0.78 | NO LATE GAS SEEN |
| *after the word, one disc with an impossible colour out:* first | +0.05 +- 0.28 / +0.09 +- 0.26 | 0.43 and 0.79 / 0.40 and 0.76 | the same |
| second | -0.10 +- 0.39 / -0.07 +- 0.38 | | the same |

**The full effect misses by 2.8 errors** in the first program and by 3.0 / 3.1 in the second. Jumps 3 and 4 billion years ago miss by 3.7 to 4.5. Smooth histories were not in the made-up skies; added afterwards (`ltg1_compare_skies.out`), they miss by 2.4, 2.7 and 3.5 (alt 3.7) for a charge 4, 5 and 7 billion years late. If the full effect were true, either program would say NO LATE GAS SEEN by mistake in 2 to 5 skies of 100.

| first program, dex of speed | seen | a gas trend without age | full late gas |
|---|---|---|---|
| edge: gas share alone | -0.051 +- 0.010 / -0.053 +- 0.010 | -0.056 | -0.059 |
| edge: gas share beside colour | -0.029 +- 0.013 / -0.031 +- 0.013 | -0.041 | -0.023 |
| edge: colour, per mag | +0.147 +- 0.064 / +0.144 +- 0.064 | +0.107 | +0.255 |
| inside: colour, per mag | +0.309 +- 0.070 / +0.297 +- 0.069 | +0.170 | +0.257 |

Discs with younger stars **are** slower, but by more inside than at the edge (young third less old third: -0.071 / -0.071 inside, -0.029 / -0.027 at the edge). Late gas asks for the reverse. Over half of the inside slope comes by itself from errors in the listed star masses (table). Red discs somewhat heavier than listed (0.66 +- 0.35 dex per mag) would do the rest.

**The test is weaker than its rules planned.** Real discs scatter more than the made-up ones, so the error of A is 0.46, not 0.26. By its own rules no row then has a vote, the main one included, so "no voting row changes it" says little. All rows but two (SPARC alone; the 71 fresh discs on alt: CANNOT TELL) give the same word all the same. Much of the extra error comes from one disc, WALLABY J124111-013526, listed redder than normal star light (g - r = 1.59). In the second program 11 of 12 rows give the word and one, discs with star images, cannot tell.

## Three more witnesses, no vote
- **Line widths (8,516 discs), read before:** colour slope +0.111 +- 0.011, full late gas asks for +0.24, longer delays +0.35 to +0.39. Too strong by 6 errors. A part is not excluded.
- **Small companions, read before:** +0.02 +- 0.09, asked +0.24 (2.2 errors), longer delays 3.6 to 4.2.
- **The gas lasts too long (`ltg1_lasts.py`, after the word).** At today's pace of star birth the gas of gas-rich discs lasts about 16 billion years (middle disc). So a disc stays gas-rich long after a jump, and at most 17 per cent can be within 2 billion years of theirs, unless all jumped at once. With jumps at any time the slope is +0.006 / +0.007, not -0.055. And all discs jumping together would show in the hydrogen of the universe, which is not seen to change over the last 2.4 billion years ([1308.1462](https://arxiv.org/abs/1308.1462), search summary read, not the paper).

## What it means
- **Late gas, the chief rival, does not carry the trend.** The plain jump that makes the trend is refused at about 3 errors, the other histories tried at 1.7 (a jump 1 billion years ago, which makes less of the trend) to 4.5.
- **Not excluded:** a small part (about half the effect cannot be told from none), and gas that came late without any trace in the stars. The second would need 88 per cent of all disc gas to have come in the last 2 billion years.
- **The trend stays without a cause.** Beside star age about half of it is left at the edge (-0.029 +- 0.013 / -0.031 +- 0.013). Made-up skies with a plain gas trend and no star age leave -0.041 +- 0.014, so this fits.
- **No win for the law.** It asks for no trend at all. Ordinary halos tied to star mass give part of the gas trend (-0.03 of -0.05) and fit the star-age slopes without any late gas.

## Doubts
- **The 217 old discs taken alone hold the word only by a hair in the second program** (A = +0.11 +- 0.47, line 0.22; first program -0.14 +- 0.31, line 0.36). At their edge hardly any gas trend is left beside colour (-0.011 +- 0.014), as late gas wants. But ordinary halos give the same pattern in made-up skies (gas -0.012, colour +0.20; seen +0.22; full late gas +0.32). The 71 new discs pull the other way and are too few to tell alone.
- **Colour is a rough clock** (scatter 0.22 dex in birth rate over star mass), and it goes with star mass errors. The one number A was built against that, on made-up skies only. By the 4000 Angstrom break in 139 discs A = +0.62 +- 0.53 / +0.63 +- 0.51: that cannot tell either way, and it leans the other way.
- **Clocks disagree where images exist** (216 discs): whole-disc colour +0.24 +- 0.33 / +0.28 +- 0.30, colour of the outer disc -0.28 +- 0.37 / -0.28 +- 0.34.
- **The kindest history hangs on light star masses.** With our listed ones it makes a third of the trend, with those weighed by motion little or none ([SWJ1](../SWJ1_star_weights_by_gas_share/RESULT.md)). That is against the idea, not for it.
- Not blind: widths, companions and part of the edges had been read against colour or star age before.
- The second program rests mostly on a forecast of each disc's lag; its four slopes alone are too weak to vote. A looser link between gas and star birth is only 2.2 errors away. Without the 10 discs that hold its number down most, picked by hand, it cannot tell.

## Mended on the way
- **The rules page is wrong in one sentence:** "If birth rates changed smoothly, no T makes the trend." That sum used our heavier star masses only. With the lighter ones a charge 5 to 9 billion years late makes most of it or all. The second program found this. The page is left as committed; no line or word hung on it.
- The two programs differ by up to two in the size of the jump's effect. The cause is a tenth of a dex in the birth rate at one colour, on which the size hangs steeply (`ltg1_compare_why.out`).
- Row 6 of the list said star ages of 888 discs are on disk. They are star masses. The list is corrected.

Files: `FROZEN_CRITERIA.md`, `ltg1_store.py`, `ltg1_size.py`, `ltg1_limit.py`, `ltg1.py`, `ltg1_far.py` with their `.out`; after the word `ltg1_after.py`, `ltg1_lasts.py`, `ltg1_compare.py`; `second_program/REPORT.md`. These discs are not read again for this.

LTG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
