# ULM1 rules: is the galaxy law an upper limit?

2026-12-24. TEST lane, ideas 934, 935, 946 and 1000 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md). Committed with the program and the made-up skies before the shape of the real misses is read. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled.

## Question
At equal ordinary mass gas-rich discs turn slower than the law says, at their edge. If the cold charge is at rest it gives the law, and any motion in it can only lower the pull. Then the law is a top edge: misses fall to one side, and further in gas-rich discs. If the cause works both ways (a trend plus even scatter), misses are even round a sloping middle.

## Known before (not blind to these)
Slope on gas share (-0.055 at the edge, about -0.07 edge less inside), the middle misses, and from the plan the total scatter of each view. **Not looked at before:** the skew of the misses, and how their scatter goes with gas share. In print the scatter of such misses round the law is usually called even, for all rings together.

## Data
SPARC 119 discs; fresh Apertif + WALLABY 164 discs (GSH1's edge lane, same cuts, above 10^9). Views: **edge less inside (main: tilt cancels, distance nearly)**, edge, inside (control).

## Models, six free numbers each, 3 per cent stray discs in both
- **EVEN:** level, slope with mass, slope with gas share, even scatter that may grow with gas share, scale of the listed errors.
- **LIMIT:** top edge, its slope with mass, one-sided loss (exponential) with a mean that may grow with gas share, even scatter, scale of the listed errors.

Reading: gain = ln likelihood of LIMIT less that of EVEN, summed over both samples.

## Lines, from 300 made-up skies each (`ulm1_rules.out`)
Made-up LIMIT discs lose 0.028 on average, growing e^2 per tenfold gas share, which makes the known slope; each disc's loss is drawn from an exponential, about as wide as halo spins squared.

| gain | EVEN, 95 % | LIMIT, 95 % | losses half as wide (TIGHT) | even with long tails |
|---|---|---|---|---|
| edge less inside | -19.9 to **-3.40** | **+0.77** to +23.0 | -9.95 to +9.7 | -23.5 to -3.9 |
| edge | -10.6 to **-0.52** | **+0.14** to +19.7 | -4.6 to +7.1 | -11.2 to -0.4 |

## Word, per footing
- **LIMIT FITS:** gain edge less inside at or above +0.77 and gain edge above -0.52.
- **EVEN, WIDE LOSSES FAIL:** gain edge less inside at or below -3.40 and gain edge below +0.14. Below -9.95 also: **TIGHT ONES TOO**.
- **CANNOT TELL:** anything else.
- **FRAGILE** if a row changes the first word: SPARC alone, fresh alone (each with its own lines), last ring but one, no stray discs, twice the stray discs, above 10^9.5, SPARC tilt 45 to 80, SPARC distance error under 15 per cent, the other footing.

Also answered, no part of the word: does scatter grow with gas share (line +0.37, from EVEN skies)? Is the inside even?

## Said beforehand
- LIMIT FITS would not name the cause: warps, streaming or stirred edges can also be one-sided. It would say that the trend is a loss.
- EVEN would not kill every upper limit: if all discs of one gas share lost the same amount, misses would look even. It would kill losses that differ from disc to disc as halo spins do, and with it the simple form of the front-runner.
- FASHI's line widths may be shown afterwards, without a vote: their reading errors have an unknown skew.
- One program, no blind repeat.
