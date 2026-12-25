# WBM16, second program: notes before the reading

2026-12-25. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED; canonical and alt are never pooled. Written from the frozen rules alone; nothing of the first program was opened. No position of a field star, control, gone pair or late pair has been opened.

## How to run

`./second_run.sh > second_run.out 2>&1`, once, after the download says DONE. It locks (`w2_lib.py`), reads (`w2_read.py`), fits (`w2_fit.py`), looks at G1 to G3 (`w2_gate.py`; stops if G1 or G2 fails), makes noise and skies (`w2_noise.py`, `w2_sky.py`), fits the link and looks at G4 (`w2_link.py`), gives the words (`w2_word.py`), then part 1 on WBM15's own stars. About one to two hours. The folder `dry` there is needed for that last step. The sums and words sit in `w2_parts.py` and are the ones the tests use. It refuses to run twice. Large files: `_external_data/wbm16_second/`.

## Choices where the rules are open

**Visits and finder**
- Inside a visit a position more than 3 widths off gets a smaller weight, none is dropped. Of two rows for one crossing the one with more positions stays.
- Of each star, visits more than 5 widths off the 9-number path are left out (at most a tenth). Made-up sets use the visits the real star used.
- Extra error per visit: chi square of the 9-number path = its freedoms, never below zero.
- Stars with under 20 visits are left out, and halves with under 10.
- Blocks for "firm" are 4 days, as for the halves.

**Part 1**
- z = plain product of the two bends (east, north) over the square of this one.
- Both recipes are divided by their own middle in the ten bins, as the stars are.
- Left-overs are first put back to full size (the path has eaten a part of them).
- MATCHED: the random bend is spread like the errors of the star's own bend; its size is set in each bin.
- k = (sum of z with hidden stars - sum without) / (cases with - cases without), on the same noise. Then n (1 - z/k) is exactly the number of cases the noise alone makes.
- **k depends on the noise in the planted skies.** With MATCHED noise only, c came out too low on made-up stars with smooth noise. So k is taken between skies with plain Gaussian noise and skies with MATCHED noise, at the point where the noise makes as many cases as are found.
- **Mended: chance does not give z = 0** but about 0.05 to 0.1, also for pure Gaussian noise. Two halves that disagree raise the scatter of the whole star, which sets the errors of both, so they fall below the line more often. The plain sum of the rules then reads c about a tenth too low. I divide by (1 - z0/k), z0 = mean z of TURNS' cases. The plain sum and its word are printed beside it.
- Planted stars are thinned by the step of the **whole star's** D. Parts 1 and 2 need each other; six rounds, starting from "nothing on a list".

**Skies**
- Recipe of WBM15's second program, own finder. Every star gets a new hidden star in every set; whether it passes our cuts is a weight, so one set of skies serves any link.
- Field stars have no partner: no limit on the orbit from it, and a third star beside them does not remove them.
- **Link.** First star by star: RUWE squared against the misfit the bend takes away, field stars with D above 20, counted among RUWE below 1.4. Then one factor on the slopes, so that the skies meet the field's middle RUWE from D = 20 to 200. The star-by-star link is shown beside it, with its own G4 and R.

**Parts 3 and 4**
- Orbits seen in positions: 3 years or more and below 3 years are one kind (only 7 teachers for the first).
- "As field stars on no list": weighted, by half of brightness.
- Teachers are not weighted.
- R = (fast pairs - Newton's) / (bending fast pairs - slow pairs' share). On the old skies this gives the rules' 2.86, 3.19, 2.61, 3.18.
- r: the same for pairs with exactly one hidden star, by its period.
- Spread of the four mixes = their standard deviation.
- Twins of gone pairs: separation from the catalogue's places, mass from brightness as in our own pairs.
- The error of q and H: 1,000 draws of pairs, gone pairs, field stars and teachers together.

## Where the rules are unclear or can be read in two ways

1. **"Only the 142 gone stars that were really fetched as teachers."** I find 123 gone stars in the control list, 60 of them on a list of kinds 1 to 4. I use those 60, by kind only.
2. **"The other half's bend along this one / this one."** Plain (taken) or weighed by the errors of the bend. Both give 0 for chance and k for real bends.
3. **"Divided by its middle" for the recipes.** Their own middle (taken) or that of the real stars. With the real one, TURNS falls far lower, since its middle D is about 0.7 of the real one.
4. **"Each step thinned to the share on no list".** Step of the whole star (taken) or of the half.
5. **k.** The rules do not say which noise the planted bends get. It moves c by up to about one error.
6. **"Left-overs of the 9-number path".** As they are, or put back to full size (taken).
7. **"The chance per star used in part 2: TURNS' step by step".** Read as TURNS on whole stars, times c / TURNS on halves. On rough made-up noise this comes out about 1.6 times too high, while the same with MATCHED is right; on smooth noise both are within the errors. I keep the rule and print part 2 with MATCHED's ladder beside it. It matters only at D of 13.8 to 20.
8. **G4 is partly circular:** the link is fitted on the field and then tested on the field. Star by star it is a real test; with the factor it is a weak one.
9. **G5 has no place in the order.** I take it as settled before the reading, by the table below (`g5.json`).
10. **"R ... read off the new ones again" at line 20 and firm:** the old R is read from the old skies at the same line.
11. **"r = the largest number in any span".** A maximum of few pairs leans high; the count of bending fast pairs is printed beside each span.
12. **Speeds of gone pairs:** in `who.npz` they are already multiplied by 0.986 (52 fast before, 49 after). They must not be multiplied again.
13. **"Blocks of 10 days"** is taken for the halves and for the turned signs.
14. **Part 4 takes the bend of a gone star as independent of the speed of its pair.** In truth a listed star in a fast pair bends more often. On made-up skies H then reads 0.79 where 1 is true. The rule's H stays the main number. Beside it stands H with the speed told: 1 - (1 - p) x (share of unbent kept pairs at this speed) / (share of gone pairs of this kind at this speed); it gives 1.00.
15. **"14,210 stars read".** WBM15 also says 14,211; I use both stars of 7,105 pairs. For the tests 5 of them were left out because they are in the control list.
16. **"Spread of the four mixes":** standard deviation (taken) or half the range.
17. **MATCHED HOLDS and TURNS HOLD need the two recipes far apart.** In my program they lie close on halves (about 5 to 10 apart, for an error of c of 10 to 14). So CANNOT TELL or NEITHER are nearly the only words my part 1 can give.

## Tests (made-up stars, or WBM15's stars)

| test | result | file |
|---|---|---|
| lock while the download runs | shut, nothing opened | tried by hand |
| planted bends of 2, 4, 8, 16 errors | come back at 0.993 +- 0.006, 0.997, 1.000, 1.000 | `w2_test_finder.out` |
| smooth noise over the line, per star | 0.0011 | same |
| my D against the older second program's, WBM15's stars | correlation 0.992, middle ratio 1.000; 114 bend here, 111 there, 109 in both | `w2_gate_dry.out` |
| part 1, chance 0.0009 per star (smooth), 6 skies | c minus true -0.9 +- 1.3 of 14; plain sum of the rules -2.3 +- 1.2 | `w2_test_part1.out` |
| part 1, chance 0.0028 (rough), 6 skies | +1.7 +- 1.0 of 41; plain sum -4.5 +- 1.0, **leans** | same |
| part 1, chance 0.0035 (rougher), 6 skies | +2.6 +- 2.3 | same |
| q, 60 skies each | true 1: 1.003 +- 0.007; true 1.4: 1.412 +- 0.009; true 0.8: 0.805 +- 0.005; scatter 0.04 to 0.07, stated 0.05 to 0.09 | `w2_test_q.out` |
| H, 16 skies, true 1 | rule 0.79 +- 0.03, **leans low** (point 14); with the speed told 1.00 +- 0.03 | `w2_test_H.out` |
| H, 16 skies, half of the excess (0.48 with the stars' own bends) | rule 0.38 +- 0.01; with the speed told 0.47 +- 0.01 | same |
| R on the old skies | 2.86, 3.19, 2.61, 3.18, as in the rules | `w2_word_dry.out` |
| dry run, WBM15's stars as the field | runs through. Lists and teachers are invented there: its q, H and words mean nothing | `w2_*_dry.out` |
| rehearsal with the real lists and made-up positions | runs through; stops when G1 fails | `w2_rehearse.out`, `w2_rehearse_stop.out` |

The errors of c are 2 to 5 times the scatter of c around the cases really made: they hold the free number of cases and half of 1 - k, as the rules ask.

## What I expect the reading to say

- G1, G2, G3 pass. G4 is open: with WBM15's stars my skies miss at D of 30 to 50 (1.14 against 1.19 +- 0.05, 7 stars), so part 4 may stand under "the skies do not fit the stars".
- Part 1: c about 45 +- 13 (WBM15's own stars give 30 to 33 +- 10 to 15), TURNS about 70, MATCHED about 60. **CANNOT TELL**, c below both.
- Part 2: nearly all above 50 on a list, a third at 20 to 30, few below.
- Part 3: **ALIKE**, q about 1.05 +- 0.07.
- Part 4: H about 0.55 +- 0.10, with the speed told about 0.1 higher; U 0.4 to 0.7. Field stars with D above 30 over the record's mix: about 0.5.

## Slips

- While waiting for a test I once searched the outputs of all background jobs of this session's folder instead of my own file. One line came back, from another agent: a public web page of ESA on known issues of Gaia DR4. It held nothing of the first program and no result. I did not look again.
- The mends of k and of z0 were made after seeing leans on made-up stars, before any new star was read.
