# RGS1 result: with the right disc sizes none of the five disc words stands as written

2026-12-22. Criteria: `FROZEN_CRITERIA.md` (04dc207659, alone, first). Changes: `DEPARTURES.md` (15). kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical / alt) graded apart, never pooled.

## In plain words

Five lanes asked whether 3,968 disc galaxies seen edge-on bend toward their neighbours. All of them took the discs 1.4 to 1.8 times too large, and none allowed for errors in masses and sizes. Both mistakes made the theories look worse than they are.

With both put right the discs still look straight. But most of the bends the theories forecast are now too small for this sample to rule out. **Only one case is still ruled out on both footings: the law's static equation on ordinary matter alone, with no limit to a neighbour's reach.** It is the static equation only: a galaxy free to fall with its halo stays flat (CLF4).

That does not make any of these theories right. It takes away one reason against them.

## The words

*Errors* = distance from the least bend the theory allows, kindest case. First with 0.55 of the forecast as the least, then with chance errors counted. The weaker one is the word.

| lane, question | old word | old errors | right sizes | and chance errors | **word now** |
|---|---|---|---|---|---|
| **SYN14**: a law that pulls stars and gas but not the halo | RULED OUT | 15.5 / 15.5 | 5.6 / 5.5, FRAGILE | 2.5 / 2.7 | **NO POWER** |
| **SYN15**: the law alone, no reach limit | RULED OUT | 17.3 / 17.9 | 10.0 / 11.2 | 5.6 / 6.3 | **RULED OUT** |
| SYN15: with a reach limit (n 8) | RULED OUT | 12.8 / 13.5 | 6.7 / 7.0 | 3.8 / 3.8 | **STRAINED, FRAGILE** |
| SYN15: "with any amount of cold halo" | RULED OUT | 11.5 or more | 3.9 / 4.6 | 1.4 / 1.8 | **does not stand** |
| **SYN16 A**: a neighbour pulls only where its halo covers the disc | RULED OUT INSIDE HALOS TOO, FRAGILE | 6.8 / 7.1 | no power | no power | **THE EDGE LEAVES ROOM** |
| SYN16 B: least size of the part that falls along (no limit; n 8) | 1.5; 2 | | 1.5; 0.5 / 1.5; 1 | 0.75; 0.5 / 0.75; 0.75 | **0.75 with no limit** |
| **CLF1 B**: does the clock fall? | THE CLOCK FALLS | 12.8 / 13.5 (SYN15's fit) | 5.4 / 5.6, FRAGILE | 3.0 / 3.1 | **NOT DECIDED / STRAINED** |
| CLF1 C: how far a neighbour's halo may reach | 2 | | 3 / 3 | no limit | **NO LIMIT** |
| CLF1 D: ruled out up to this cancelled share, no reach limit (with one) | 0.9 / 0.95 (0.8 / 0.9) | | 0.7 / 0.7 (0.5 / 0) | 0 / 0 (none) | **only 0, only with no limit** |
| **CLF2**: one stiffness today | FAILS; 0 to 6.3 per Mpc out | 5.8 to 7.6 | STRAINED / FAILS; 0 to 1 / 0 to 2 out | no power | **THE DISCS ARE SILENT** |

- CLF1's and CLF2's disc words had already been withdrawn for galaxies free to fall (CLF4). They are redone here only so that the numbers on their pages are right.
- SYN15's QUMOND form stays NO POWER: smaller discs bend less.
- **SYN14 beside the word.** Without a reach limit: 8.3 / 8.5 errors, 4.0 / 4.2 with chance errors, STRAINED. With a thinner halo the discs see less: 70 or 50 per cent of the paper's halo has NO POWER once chance errors count (2.5 to 3.6 errors), 35 per cent and less has none even at 0.55.

## Does the word of other lanes hang on the wrong sizes?

Listed, not edited.

| lane | what it took from the discs | its word |
|---|---|---|
| SDA1 | the right sizes from the start | not affected |
| SYN17, SYN18 | nothing | not affected |
| BLW3, BRC3 | NO POWER for the member that votes | stands; smaller discs see less. BRC3's row "X = 1, RULED OUT" (5.9 / 7.3 errors) does not |
| CLF3 | bends already found too small to matter | stands |
| CLF4 | "the discs cannot tell" | stands, and is firmer |
| OVL1, version 1 | STRAINED (2.6 / 3.8 errors) | that row has no weight; light in the web still excludes version 1 |
| BLW6 | the discs are one of four rows that fail | that row (0.24 / 0.29 against 0.12) has no weight; three other rows still fail |
| ALL17 | "STRAIN 3.2" on canonical | no weight; its page already says so; no gate reads it |
| NWT33, addition | "galaxies keep at most about a tenth of their lump" | **falls as a disc result.** G11a still fails |
| NWT synthesis | the disc test as an obstacle to NWT9, NWT26, SYN11 | **falls as an obstacle.** Other failures remain |
| TTG1, TTG1N draft | SYN14's 15.9 / 15.8 | redone by RDS1; quote its numbers |

**Pages that still quote the old numbers:** NWT `SYNTHESIS.md` (lines 5 to 9, 19, 35, 79, 89, 100, 106), `FROZEN_ADDENDUM_JOIN_DISCS.md`, NWT33 `RESULT.md` (3 to 11); `WINS_AND_PUBLISHING.md` (41, 63, 64, 125); SYN `SYNTHESIS.md` (27 to 29, 89, 90); MBF `SYNTHESIS_2026-12-22.md` (100, 104, 110) and MBF13; BLW6, BRC3, PKW3, OVL1; OPR5 (57, 58, as withdrawn); CLF4 (90, 92).

## Checks

- **The old numbers come back.** With the old sizes and window every program returns the old lanes' fits on both footings, and the second programs do too (96 checks, `rgs1_check.out`, `rgs1_second.out`).
- **Planted bends come back** in 396 of 410 made-up cases; the 14 that do not have no word (`rgs1_mocks.out`). They come back slightly too strong, which is unkind to the theories, not kind.
- **Sabotage:** a full bend planted in the real shapes changes every word of SYN14 and SYN15 (exit 1).
- **Second programs, right sizes:** they agree for CLF1 and CLF2. **For SYN14 and SYN16 they are stronger:** SYN14 RULED OUT at 5.1 / 5.3 errors with chance errors, SYN16 RULED OUT at 8.9 / 8.7 for two readings of three. They use stronger pulls and their own noise. By the rule fixed first, the weaker word counts.
- **One check missed its line:** SYN15 without a limit had to return SDA1's 10.7 / 11.1 and reads 10.0 / 11.2. The cause is how the noise is grouped; with SDA1's way it returns 10.6 / 10.9.

## What it hangs on

- **The factor for chance errors.** 0.59 for the law alone (from SDA1), 0.47 for SYN14. For SYN16, CLF1 C, CLF2 and SYN15's rows with a halo the 0.47 is borrowed, not derived for them.
- **The halo's inner slope.** With slope 1 SYN14 reads STRAINED (3.2 / 2.9 errors) instead of NO POWER.
- **SYN14 at 0.55 is FRAGILE:** sizes 0.8 times smaller, or own masses twice as large, make it weaker again, down to NO POWER.
- **The same images, pulls and fitting code as SYN14.** A fault there would hit both.
- **RDS1 redoes SYN14 separately.** Its words will be put beside these on SYN14's page; the weaker counts.

Information only; adopts nothing; changes no gate word.
