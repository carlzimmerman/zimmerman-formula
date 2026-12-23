# MSS1 result: with all star masses on one scale, the findings of RBS1, KND1 and LVM1 stand; two words on alt change by a hair; and the red/blue label is on two scales too

2026-12-22. Criteria 554033f122 (alone, first); build and its checks b0204c9726 (before any speed or shear on corrected masses was read); `DEPARTURES.md` D1 to D4. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**CLOSED the same day (lane RBC1, `../RBC1_red_blue_closing/CLOSING.md`).** RBS1's word is NOT DECIDABLE and KND1's word 2 is replaced; see there. DESI's own star masses are not only on two scales, they are also noisy (0.12 dex red, 0.17 dex blue).

**In plain words.** The DESI group catalogue gives star masses on two scales without saying so. Galaxies whose redshift came from SDSS, about one in seven of our hosts, carried another catalogue's masses, 0.16 dex (45 per cent) higher for red galaxies and about 0.1 dex for blue ones. Lane LDR1 found it. Here all masses were put on DESI's own scale and the three lanes that used them were run again, programs unedited. Red galaxies need slightly more than published, blue ones too, and the gap between them hardly moves. Two words sat on their lines and tipped over. Neither is worth more than "on the line". **Not finished:** while tracing a doubt we found that the catalogue's red/blue label is on two scales as well. Repairing it moves RBS1 back over its line on both footings (after the fact, no word). KND1 and LVM1 were not run with it here. **Done since by lane MSS2 (`../MSS2_all_repairs/RESULT.md`): the words and numbers to quote are there.**

## Words, published -> corrected

| | canonical | alt |
|---|---|---|
| **RBS1**, gap in the companions' speeds | NOT SETTLED -> NOT SETTLED: **STANDS** | GAP CONFIRMED BY SPEEDS -> NOT SETTLED: **CHANGED** |
| X, red need over blue need | 2.54 [2.01, 3.37] -> 2.49 [1.94, 3.24] | 2.56 [2.01, 3.39] -> 2.51 [1.94, 3.26] |
| N red; N blue | 2.68 -> 2.89; 1.05 -> 1.16 | 2.25 -> 2.43; 0.88 -> 0.97 |
| **KND1** word 1, central speed | CENTRAL SPEED CARRIES IT: **STANDS**, no longer fragile | the same |
| gap left at equal central speed, X_S | 1.32 [0.89, 2.16] -> 1.22 [0.79, 1.67] | 1.32 [0.89, 2.17] -> 1.22 [0.78, 1.67] |
| **KND1** word 2, stars weighed inside | WEIGHING CLOSES IT: **STANDS** [FRAGILE] | CANNOT TELL -> WEIGHING CLOSES IT: **CHANGED** [FRAGILE, 7 of 10 rows turn it back] |
| left for gas, red; blue | 1.02 -> 1.18 +- 0.28; 0.11 -> 0.13 +- 0.27 | 0.62 -> 0.73 +- 0.24; -0.05 -> 0.03 +- 0.24 |
| **LVM1**, does light feel the extra pull | LIGHT FEELS IT TOO: **STANDS** [FRAGILE] | the same [FRAGILE] |
| f, share of the extra pull that light feels | 0.96 +- 0.11 -> 0.86 +- 0.10 | 0.97 +- 0.11 -> 0.88 +- 0.10 |

**A second program, written blind, with its own correction, gives the same corrected word in all eight cells:** RBS1 X 2.54 / 2.55, NOT SETTLED on both; KND1 X_S 1.09 on both, left for red gas 0.86 +- 0.23 / 0.45 +- 0.19 and blue 0.24 +- 0.23 / 0.07 +- 0.20; LVM1 f 0.90 +- 0.12 / 0.92 +- 0.11.

## A second fault, in LVM1
LVM1's f fell from 0.96 to 0.79 in the first corrected run, too much for a change in one host of seven. Traced: hosts in both runs give the same lens sums to the last digit; what moved was the signal round the random points that is taken off. LVM1 used five per host. Twelve independent sets of five give f between 0.83 and 1.03 with the old masses, scatter 0.06. With 60 points per host:

| canonical | 5 points | 60 points |
|---|---|---|
| masses as published | 0.96 +- 0.11 | 0.90 +- 0.09 |
| masses corrected | 0.79 +- 0.11 | **0.86 +- 0.10** |

So the mass scale costs 0.04, and the published draw was a lucky high one. The rule "60 points, corrected masses, gives the word" was committed before any run with 60 (D2). **My first run of it was void:** a unit factor was left out, so the random points took nothing off (D3, `wrong_units/`). It showed because the twelve sets then scattered by 0.003. A check now asks that LVM1's own five points come back exactly; they do.

## What the correction did
- Shift of the flag -1 masses to DESI's scale: about -0.16 dex red, -0.12 blue, fitted on galaxies that have both numbers. After it both kinds of galaxies agree within 0.01 dex (MA2, with a curvature term, D1), and the weighed galaxies and the hosts of KND1 sit on one scale (red -0.132 and -0.138, blue -0.037 and -0.054 against Wisconsin). The blind program checked it against masses predicted from colour and brightness, without Wisconsin's numbers: red flag -1 galaxies lay 0.16 to 0.18 dex above the flag 0 ones before, within 0.015 after.
- With the old masses the build gives RBS1's catalogue and pairs back exactly (MA1).
- **Hosts that need no correction** (DESI redshifts only, no word): RBS1 X 2.62 [2.01, 3.38] / 2.64 [2.01, 3.40]; KND1 X_S 1.18 +- 0.28, left for red gas 0.94 +- 0.27 / 0.53 +- 0.23, blue 0.02 +- 0.29 / -0.05 +- 0.26. RBS1's lower edge is on the line again; there is nothing to settle there with these data. This row is not the fairer one, see below.

## The red/blue label is on two scales too (post hoc, sets no word)
QUIESCENT is the label all three lanes split by. Wisconsin's spectral coefficients exist for both kinds of galaxies, so one index can be read against both labels (`mss1_label.py`). On DESI-redshift galaxies not used to learn it, it agrees with the label for 93 per cent and gives the same red share (72 per cent). On SDSS-redshift galaxies it finds 78 per cent red where the label says 68: of those labelled blue 32 per cent are red by the index (13 per cent of the DESI ones), of those labelled red almost none are blue. The SDSS label is the stricter one. RBS1's measure, masses corrected:

| | hosts red / blue | X canonical | X alt |
|---|---|---|---|
| label as in the catalogue (gives the word) | 11,186 / 3,502 | 2.49 [1.97, 3.24] NOT SETTLED | 2.51 [1.98, 3.26] NOT SETTLED |
| label on one scale | 11,396 / 3,258 | 2.87 [2.20, 3.76], would read GAP CONFIRMED BY SPEEDS | 2.89 [2.21, 3.79], the same |

The need of blue galaxies falls from 1.16 to 1.01 (alt 0.97 to 0.85), of red ones it stays (2.91 / 2.44). So RBS1's word cannot be called settled in either direction until masses and labels are repaired together under a plan written down first, with a second program. The same holds for KND1's word 2, which hangs on what blue galaxies have left. (300 draws with another seed: the intervals differ from the table above by up to 0.03.)

## The corrected hosts need more than the others: DESI misses galaxies in crowded spots (post hoc)
The blind reader's main doubt: after the correction the hosts with an SDSS redshift, 9 per cent of the red ones and 14 of the blue, need 5.5 [3.5, 9.4] star masses in red against 2.7 [2.3, 3.1] for the rest (canonical), and they cause most of the rise in N. Three checks:
- **Not unseen neighbours.** Keeping only hosts with no unmeasured bright target within 1 Mpc leaves it: 4.8 against 2.4 (`mss1_trace.py`).
- **Not the other catalogue's way of weighing.** Galaxies with both numbers and a DESI redshift, given Wisconsin's number plus the shift as if DESI had missed them, need 2.7; with DESI's own mass 2.6 (`mss1_swap.py`).
- **It is where they are.** DESI has no redshift for 3 per cent of the lone red hosts with fewest targets within 3 arcmin and for 16 per cent of those with most (blue 7 and 21): its fibres run out in crowded spots. Such hosts have 1.2 companions each against 0.75, and faster centres at equal star mass (+0.024 +- 0.003 dex). Among DESI-redshift hosts crowding alone raises the need from 2.4 to 3.0 (red) and 0.7 to 1.2 (blue). At like crowding what is left, 4.8 [2.9, 9.2] against 3.0 [2.6, 3.5], is 1.6 errors (`mss1_crowd.py`).

The stricter label adds to it: SDSS "red" hosts are the older ones, which need more, and SDSS "blue" ones hold galaxies that are not blue. With the label repaired the SDSS-redshift hosts still need 4.3 [2.7, 6.9] in red.

So a sample of DESI redshifts only leans towards empty places and reads low. The full sample is the fairer one, and by the plan it gives the words.

## What it means
- **Red against blue stays real** (X = 1 is out by about 7 errors), and most of it goes with central star speed, now a little more firmly.
- **What the law asks for got steeper.** Red galaxies in the fastest third of central speed must hold 2.6 +- 0.7 star masses of gas (alt 1.8 +- 0.6; published 2.0 and 1.4), the slowest third next to none.
- **Light feels most of the extra pull, 0.86 +- 0.10.** Red galaxies alone give 0.77 +- 0.11, two errors below 1; both programs show it. No finding, but the next larger shear map should look there first.
- None of this favours the law over ordinary halos.

## CLF4's fall of companions, run again (D4)
CLF4's step B takes LVM1's data straight in: would companions fall as slowly as a halo held to its galaxy asks? Its weakest sample votes, and that sample was high before (1.35 with no slow fall at all), which kept slow fall allowed. With both faults repaired it reads 1.07 +- 0.20, and slow fall does worse:

| mildest version, mu_K per Mpc | published, main / weakest | corrected, main / weakest | word |
|---|---|---|---|
| 0, canonical | 7.7 / 2.7 errors | 8.8 / 4.4 | ALLOWED -> **STRAINED** |
| 0, alt | 7.5 / 2.5 | 8.6 / 4.2 | ALLOWED -> **STRAINED** |
| 2, canonical; alt | 5.4 / 1.4; 5.2 / 1.2 | 6.4 / 2.9; 6.2 / 2.7 | ALLOWED |
| 3.5, canonical; alt | 4.2 / 0.7; 3.9 / 0.5 | 5.1 / 2.1; 4.9 / 1.9 | ALLOWED |

Nothing reaches RULED OUT (5 errors on the weakest sample), so CLF4's lane word REOPENED does not change. But its price is higher than its page says: the weaker sample no longer disagrees with the main one. CLF4's page belongs to its own session, which has been told; it is not edited here. One program only, no blind repeat of this step.

## Limits
- FSK1 and RGX1 were not rerun: 1.4 per cent of their red lenses have flag -1, and FSK1 has a row without them.
- The correction is an average line. Single galaxies scatter by about 0.1 dex round it.
- Colours (G_R) and absolute magnitudes of flag -1 galaxies are on another scale too (blind reader: G_R lower by 0.03 to 0.20, red M_r brighter by about 0.05). Not corrected; rows that cut on G_R mix scales.
- In the blind program KND1's word 2 on canonical reads RED STILL SHORT when pairs are weighted (2.17 +- 0.33 left for red gas); this lane's program has no such row.
- LDR1 finds that background pairs counted in the law's average make KND1's and LVM1's needs about 5 per cent high. Not repaired here.
- The lanes' own known answers and twins were run again on corrected masses. RBS1 passes all; LVM1 passes all; KND1 passes all but KA2, which fails as worded exactly as in the first run and passes once the cells' own trend is taken off. (KND1's KA4 prints FAIL because it compares with the old LVM1 numbers 3.08 / 1.28; against the corrected 3.30 / 1.39 its 3.34 / 1.39 passes.) RBS1's KA3 needed one table built by hand.

**For any later lane:** never use LOGMSTAR, QUIESCENT, G_R or ABS_MAG_R of this catalogue without looking at Z_ASSIGNED_FLAG, and do not cure it by dropping flag -1: that drops crowded places.

**Files.** `mss1_build.py`, `mss1_compare.py`, `mss1_randoms.py`, `mss1_trace.py`, `mss1_swap.py`, `mss1_crowd.py`, `mss1_label.py`, their outputs, `corrected/` (the three lanes' outputs on corrected masses; `_60` are LVM1's with 60 random points, `old` and `new` the masses), `wrong_units/` (void), `blind_repeat/`. Data outside git: `_external_data/mss1/`, `_external_data/mss1_blind/`.

Termination line: MSS1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
