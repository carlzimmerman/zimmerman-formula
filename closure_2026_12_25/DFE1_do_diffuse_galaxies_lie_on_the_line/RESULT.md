# DFE1 result: are the slow diffuse galaxies only the far end of the gas-share puzzle? NOT REPEATED. The first program says TWO PUZZLES, the blind second one CANNOT TELL, on both footings

2026-12-25. TEST lane, ideas 961 and 962 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its row 12). Rules, programs and power table committed before the reading (eaa910f3d6). A second program was written blind to the first and sealed before it read (`second_program/`). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Pairs are canonical / alt, never pooled. Speeds are log10 of seen over the law's.

## The question
Gas-rich discs turn a little slower than the law says. The gas-rich ultra-diffuse galaxies on Leisman et al.'s list turn far slower. **Is that one puzzle or two?** If one, ordinary galaxies of the same mass with as much gas must be as slow. ALFALFA holds over 2,000 of them.

## The words
| | canonical | alt |
|---|---|---|
| First program | **TWO PUZZLES**, FRAGILE | **TWO PUZZLES**, FRAGILE |
| Second program, blind | **CANNOT TELL**, FRAGILE | **CANNOT TELL**, FRAGILE |
| **Lane, by the rules page** | **NOT REPEATED** | **NOT REPEATED** |

| numbers | first, canonical | first, alt | second, canonical | second, alt |
|---|---|---|---|---|
| listed diffuse galaxies (92; 94) | -0.180 +- 0.031 | -0.192 +- 0.035 | -0.183 +- 0.064 | -0.165 +- 0.082 |
| line of the others at their gas share and mass (2,440; 2,211) | -0.021 +- 0.004 | -0.044 +- 0.004 | -0.038 +- 0.007 | -0.065 +- 0.007 |
| **gap by gas share** | **-0.159 +- 0.043** | **-0.148 +- 0.047** | **-0.145 +- 0.071** | **-0.100 +- 0.087** |
| gap with spread of stars beside it | -0.159 +- 0.044 | -0.157 +- 0.047 | -0.124 +- 0.099 | -0.138 +- 0.096 |
| others' slope per tenfold gas over stars | -0.049 +- 0.007 | -0.050 +- 0.008 | -0.057 +- 0.009 | -0.058 +- 0.009 |
| others' slope per magnitude of spread of stars | -0.008 +- 0.004 | -0.006 +- 0.004 | +0.004 +- 0.004 | +0.003 +- 0.004 |
| **unlisted galaxies as diffuse (150; 178)** | **-0.013 +- 0.012** | **-0.037 +- 0.010** | **-0.004 +- 0.010** | **-0.021 +- 0.010** |

**Neither program says one line, in any voting row.**

Rows that turn the word: in the first program to CANNOT TELL, three on each footing (beyond 60 Mpc; best SDSS pictures, only 26 listed ones; and all gas discs lying with the stars on canonical, or axis ratios from other pictures on alt). In the second, one row on each, to TWO PUZZLES (no weight for being found).

## What both programs agree on
- **Ordinary galaxies with as much gas are not as slow.** They read 5 to 14 per cent slow at the listed ones' place; the listed ones read 32 to 36 per cent slow.
- **A small lag with gas share is there at this mass too:** about 11 to 12 per cent slower for each tenfold more gas over stars.
- **Spread of stars by itself slows nobody.** Galaxies as diffuse as the listed ones, but on no list, turn within 1 to 8 per cent of the law.
- **"Same line and same spread of speeds" is ruled out** for the listed ones, at 3 to 4 errors.

## Why the programs differ
Same gap, larger error. The second program lets the listed ones have a wide spread of speeds, up to 0.25 dex. A wide spread with the wide lines too faint to be found looks much like slow turning, and its fit (even places in ten bins) cannot part the two.

It asked whether the first program's own power table had made-up listed galaxies too easy to see. **They were, somewhat** ((signal / 6.5) squared had a middle of 2.5 / 2.2 in the skies looked at, the real ones 1.8). So the first program was tried again on 48 made-up skies with signals like the real ones (`dfe1_signal.py`, no vote, canonical, listed galaxies only, line held):

| made-up world, 16 skies each | level read back | gap past 2.5 errors | level as low as the real -0.180 |
|---|---|---|---|
| 0.17 low, spread 0.15 | -0.180 | 16 | 6 |
| on the others' line, spread 0.18 (the second program's way out) | -0.049 | 0 | 0 |
| on the others' line, spread 0.08 | -0.028 | 0 | 0 |

So a wide spread alone does not make what the first program reads. This was done after both words were known and changes neither.

## What stays open: tilt (after the word, no votes)
A disc seen face-on has a narrow line at any speed, and looks fainter for its area. A list chosen by faintness may prefer such discs.
- **It could serve, if pictures are poor guides to tilt.** With shape errors free up to 0.45 the listed ones fit on the others' line as well as off it (0.8 errors lost). That takes shape errors near 0.25 and a strong preference for round ones. With shape errors held to 0.12 it is refused at 4.4 errors (`dfe1_tilt_*.out`). Two pictures of the same listed galaxy differ by 0.10 each.
- **A middle tilt near 44 degrees** would put them on the line (second program).
- **Hydrogen maps say the pictures do mislead for some.** For 11 mapped ones the middle tilt is 27 degrees by FMX1's own fits, 51 by picture. That lifts their middle level from -0.40 to -0.19 +- 0.04 on canonical, -0.42 to -0.21 on alt: half the miss, not all. With the published tilts of 7 they stay at -0.32 / -0.33. The mapped ones look slower than the rest of the list to begin with (-0.40 against -0.23 one by one), so this lift must not be carried over to the others.
- **Two with safe tilts** (AGC 242019 at 70 degrees, AGC 248945 at 66, published) still read -0.22 and -0.23 / -0.24 and -0.25.
- **Listed and unlisted put back together** (231, so that no list chooses by roundness) read -0.005 / -0.025 +- 0.011 with random tilts and no shapes used. But the fit does not make as many very narrow lines as are seen, and without any model their widths are still lower than those of bright-disc galaxies, by 0.093 +- 0.018 (first) or 0.061 +- 0.020 (second). So the group as a whole is not clearly on the law either.

## Two more doubts on the listed ones
- **Pictures.** 66 of the 92 have SDSS pictures flagged as poor. Others with poor pictures sit lower too (-0.073 / -0.106 against -0.004 / -0.030). Beside those alone the gap falls to -0.109 +- 0.048 / -0.086 +- 0.047. Poor pictures may stand for poor star masses, poor shapes, or truly odd galaxies.
- **Listed and unlisted are not alike.** The unlisted are bigger (half-light radius 5.5 against 2.8 kpc), hold more stars (10^8.4 against 10^8.0) and look flatter (0.43 against 0.66). In a box of near twins (36 listed, 41 unlisted) the levels are -0.167 +- 0.061 against -0.018 +- 0.021 / -0.163 +- 0.072 against -0.024 +- 0.022, but even there the unlisted look flatter (0.37 against 0.67). Flat against round at equal spread is what a choice by tilt would leave.

## What it means
- **Gas share is not seen to join the two puzzles, and neither is spread of stars.** But "two puzzles" is not established: the blind program could not say it.
- **If the gap is real,** galaxies of like star mass, gas mass and spread turn at different speeds. No law and no halo recipe that reads only these could hold both.
- **If it is tilt,** the listed ones are ordinary discs seen nearly face-on, and that old miss of the law shrinks. The maps support part of this, not all.
- **No win for the law, and none for ordinary halos.**
- **For the gas-share puzzle:** it must be solved among ordinary discs, at its own small size. The diffuse ones cannot be used as its far end.
- **What would decide it:** hydrogen maps for listed galaxies picked without regard to width, enough to give each its own tilt. No reading of single-dish widths will. These widths are not read again for this.

## Mistakes and doubts
- **The rules page says fifteen voting rows. There are fourteen.**
- **It says shapes and star masses come from the same pictures on both sides.** Not so: only 26 of the 92 listed ones have the colour-based star mass that 87 per cent of the others have; the rest carry the infrared one, which reads 0.17 to 0.28 dex higher where both exist. Stars are a fourteenth of what the listed ones hold, so this moves the law's speed little. The second program put both sides on the infrared scale: no change of word.
- **The power table was somewhat too kind** (above).
- The two programs count differently (92 / 2,440 / 889 against 94 / 2,211 / 955). The second could not explain all of the difference, nor can the first.
- The spread of the unlisted ones needs the Siena atlas, which takes galaxies 20 arcsec wide at least, so small faint ones are missing there.
- Not blind to the raw middle widths (55 against 113 km/s) nor to HBM1 to HBM3.
- The second program's own slips are in its [REPORT.md](second_program/REPORT.md).

## Files
`dfe1_table.py`, `dfe1.py`, `core.c`, `dfe1_rules.out`, `dfe1.out`, `dfe1.json` the reading; after the word: `dfe1_after.py` (widths without a model), `dfe1_twins.py`, `dfe1_whole.py`, `dfe1_fitcheck.py`, `dfe1_tilt.py`, `dfe1_points.py` (the second program's points), `dfe1_maps.py`, `dfe1_signal.py`, each with its `.out`; `second_program/` the blind one with its seal.

DFE1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
