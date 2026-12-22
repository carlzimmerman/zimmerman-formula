# MSS1 blind second program: report

2026-12-22. Written from FROZEN_CRITERIA.md, the three lanes' own blind programs and the catalogues. None of this lane's other files was opened and none of its corrected numbers was seen. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

## The fault is real
- Flag -1 galaxies carry Wisconsin's own number: 94 per cent of the red and 68 per cent of the blue matched ones agree within 0.005 dex (hosts' mass range: 94 and 88). Flag 0 galaxies: 1 to 2 per cent, and they lie lower by 0.18 (red) and 0.13 dex (blue) in the median.
- **A check that does not use Wisconsin at all:** star mass predicted from apparent r and redshift, learnt on flag 0. As published, flag -1 galaxies sit above flag 0 ones by 0.16 to 0.18 dex (red) and 0.10 to 0.14 dex (blue).
- **More than star mass is on two scales.** At equal mass and redshift, G_R of flag -1 is 0.03 to 0.20 lower and ABS_MAG_R of the red ones about 0.05 brighter (`why.py`). Not corrected here. Any row that cuts on G_R mixes scales.

## Own correction
Running median, no line: each flag -1 galaxy gets the median (DESI less Wisconsin) of the 600 flag 0 galaxies of its colour nearest in mass and redshift. Mean shift -0.164 (red), -0.117 dex (blue).
- Flags agree afterwards within 0.001 (red) and 0.013 dex (blue) in every 0.2 dex bin from 10.7 to 11.5. That is nearly so by construction.
- Against the photometric prediction, flag -1 less flag 0 is +0.01 (red) and about +0.02 dex (blue; not usable above 11.1). That is not by construction.

## Known answers
With the masses as published the copies give back all three earlier reports exactly (difference 0; RBS1: the main and window rows). On corrected masses: KND1's controls repeat (KA1, KA3 and KA5 pass; KA2 fails as worded, as before, and passes with the mass trend off); LVM1's all pass; RBS1's: planted width 0.75 comes back within 0.004, X = 1 reads NO SUCH GAP in 98 and 100 per cent, X = 3.3 reads GAP CONFIRMED in 92 on both footings; hosts moved by 6000 km/s still show a blue share of 0.06 +- 0.03, as before.

## Numbers
Brackets: RBS1 2.5 to 97.5 per cent; KND1 2 sigma; the rest 1 sigma. Draws: RBS1 1000, KND1 300 (rows 200).

| lane, footing | quantity | published | corrected | flag 0 hosts only | word before | word after |
|---|---|---|---|---|---|---|
| RBS1 canonical | X | 2.59 [2.02, 3.35] | 2.54 [1.97, 3.23] | 2.62 [1.98, 3.45] | GAP CONFIRMED | **NOT SETTLED** |
| | N red / blue | 2.73 / 1.06 | 2.96 / 1.16 | 2.73 / 1.04 | | |
| RBS1 alt | X | 2.60 [2.03, 3.37] | 2.55 [1.98, 3.25] | 2.63 [1.98, 3.47] | GAP CONFIRMED | **NOT SETTLED** |
| | N red / blue | 2.30 / 0.88 | 2.48 / 0.97 | 2.29 / 0.87 | | |
| KND1 canonical | X0 | 2.25 [1.62, 3.04] | 2.15 [1.49, 2.95] | 2.26 [1.54, 3.27] | | |
| | X_S | 1.14 [0.79, 1.64] | 1.09 [0.72, 1.68] | 1.09 [0.67, 1.69] | CENTRAL SPEED CARRIES IT | same |
| | N red / blue | 2.80 / 1.25 | 3.07 / 1.43 | 2.80 / 1.24 | | |
| | W red / blue | 2.06 / 1.13 | 2.21 / 1.19 | 2.18 / 1.18 | | |
| | left for gas, red | 0.74 +- 0.20 | 0.86 +- 0.23 | 0.62 +- 0.21 | WEIGHING CLOSES IT | same |
| | left for gas, blue | 0.12 +- 0.20 | 0.24 +- 0.23 | 0.06 +- 0.23 | | |
| KND1 alt | X0 | 2.26 [1.62, 3.06] | 2.16 [1.49, 2.97] | 2.27 [1.54, 3.29] | | |
| | X_S | 1.14 [0.78, 1.64] | 1.09 [0.72, 1.69] | 1.09 [0.67, 1.70] | CENTRAL SPEED CARRIES IT | same |
| | N red / blue | 2.35 / 1.04 | 2.58 / 1.20 | 2.35 / 1.04 | | |
| | W red / blue | 1.98 / 1.07 | 2.13 / 1.13 | 2.10 / 1.12 | | |
| | left for gas, red | 0.37 +- 0.17 | 0.45 +- 0.19 | 0.25 +- 0.18 | CANNOT TELL | **WEIGHING CLOSES IT**; flag 0 only: CANNOT TELL |
| | left for gas, blue | -0.03 +- 0.18 | 0.07 +- 0.20 | -0.09 +- 0.20 | | |
| LVM1 canonical | f joint (red, blue) | 1.01 +- 0.11 (0.86, 1.33) | 0.90 +- 0.12 (0.78, 1.22) | 0.89 +- 0.12 (0.75, 1.35) | LIGHT FEELS IT TOO | same |
| LVM1 alt | f joint (red, blue) | 1.02 +- 0.11 (0.88, 1.33) | 0.92 +- 0.11 (0.80, 1.23) | 0.91 +- 0.11 (0.77, 1.35) | LIGHT FEELS IT TOO | same |

"Published" is each lane's own blind program. RBS1's main program read NOT SETTLED on canonical and GAP CONFIRMED on alt.

LVM1 takes N from the speeds. The blind program had been handed it, so I moved it by the ratio (corrected over published) that KND1's blind fit gives on all lone hosts: 1.084 red, 1.083 blue.

## Which words stand
- **LVM1 stands, but the number falls by one error and leans on its rows more.** Rows that change the word: one before, five now (two-body force, pairs weighted, hosts below z 0.16, hosts with a companion, middle ring left out). About half the fall comes from the light hosts (f 0.96 with the old N), half from the larger N.
- **KND1 word 1 stands on both footings, firmly among the frozen rows I ran.** The published row that broke it (speeds without calibration) now keeps it. The slope from blue galaxies alone, not a frozen row, reads COLOUR KEEPS IT, X_S 1.84 [1.01, 3.33].
- **KND1 word 2, canonical, stands, FRAGILE.** Four frozen rows I ran change it: matched cells, pairs 30 to 200 kpc and z below 0.1 (CANNOT TELL), and pairs weighted, which now reads RED STILL SHORT (2.17 +- 0.33 left for red). The page's sentence that no row says so does not hold in this program.
- **KND1 word 2, alt, changes by a hair and should not be leaned on.** The word needs the blue remainder above zero: it is 0.07 +- 0.20. Flag 0 hosts alone give -0.09, the photometric star masses -0.01: both CANNOT TELL.
- **RBS1 changes on both footings, by a hair.** The lower end moves from 2.02 / 2.03 to 1.97 / 1.98 round a line at 2.0. All five seeds agree (1.95 to 1.99), and flag 0 hosts, which need no correction, say the same. The substance does not move: X is 2.5 and X = 1 stays far out in every row.

## Hosts or weighed galaxies (KND1, left for gas)
| | canonical red | canonical blue | alt red | alt blue | alt word 2 |
|---|---|---|---|---|---|
| published | 0.74 | 0.12 | 0.37 | -0.03 | CANNOT TELL |
| hosts corrected only | 0.96 | 0.29 | 0.55 | 0.11 | CLOSES |
| weighed corrected only | 0.64 | 0.07 | 0.28 | -0.07 | CANNOT TELL |
| both | 0.86 | 0.24 | 0.45 | 0.07 | CLOSES |

The two pull in opposite directions; the hosts pull about twice (red) to three times (blue) as hard. The alt change comes from the hosts alone. The hand forecast in the criteria (need outside grows less than the weight) came out the other way round.

## What is fragile
- **Flag -1 hosts are odd even after the correction.** Alone they need 5.7 [3.7, 9.0] star masses (red) and 2.2 [1.1, 3.9] (blue), against 2.96 and 1.20 for flag 0 (canonical): 2.8 and 1.9 errors apart. With their published masses they agreed (2.6, 1.2). This is about 12 per cent of the red and 17 per cent of the blue hosts with companions, and it makes the whole rise of N. It may be chance, or these galaxies differ, for example in how DESI came to miss them; not traced. The two mass checks above speak against a wrong shift.
- So the row with flag 0 hosts only is the cleaner answer. It gives the published N almost unchanged.
- Few flag 0 galaxies lie below z 0.05, where many weighed galaxies are. The blue weighed ones shift by only 0.02 dex in the median; a straight line in redshift may give more.
- Not run: the rows the blind programs never had (Wisconsin masses throughout, g - r cut, orbits, two-body force in KND1); RBS1's shuffled labels. RBS1's checks used 40 mocks a kind (80 for the plain Gaussian) in place of 100 (200).

**Files.** `look.py` (fault), `correct.py`, `why.py`, `build.py` (makes `copy_*.py`), `run_*.sh`, `queue*.sh`, `nmotion.py`, `handn.py`, `table_rbs1.py`, `rbs1_checks.py`, `out_*`. Big files: `_external_data/mss1_blind/`.

Termination line: MSS1 blind; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
