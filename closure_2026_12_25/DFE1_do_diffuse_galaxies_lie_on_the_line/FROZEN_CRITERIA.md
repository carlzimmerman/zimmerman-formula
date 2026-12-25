# DFE1 frozen criteria: do the diffuse gas-rich galaxies lie on the line that ordinary galaxies draw?

2026-12-25. TEST lane, ideas 961 and 962 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its row 12). Committed with the programs and the power table before any width of these galaxies was set beside a width the law asks for. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt, never pooled. No download.

## 1. The question
Two puzzles stand on record.
- **Gas share:** at one ordinary mass, discs with more gas over stars turn slower at their edge than the law says (GSH1, CGS1; smaller once widths are read as lines, LWT1).
- **Diffuse galaxies:** the gas-rich ultra-diffuse ones turn far too slowly (G10c; HBM1 to HBM3).

The diffuse ones hold some ten times more gas than stars. **Are they only the far end of the first puzzle?** If yes, ordinary galaxies with as much gas must be as slow.

## 2. What is new
Earlier lanes set the diffuse galaxies beside about 15 SPARC galaxies like them (CDT1, RDU1, SVO1). ALFALFA holds about 2,400 others of the same ordinary mass, seen by the same telescope, with shapes and star masses from the same pictures (Durbala et al. 2020), many with as much gas. The same faults then sit on both sides and mostly cancel. Some 150 of them are even as diffuse as the listed ones, but on no list.

## 3. Known before (not blind)
HBM1 to HBM3's numbers and GSH1's trend. RDU1's word (no observed trait carries the gap). While counting galaxies for this page I saw two middle widths as listed: 55 km/s for the listed diffuse ones, 113 for others of like gas share and mass, tilts not looked at. So a gap in gas share is expected. **Not known:** its size with tilts, noise and mass treated alike; what the others' speeds do with gas share or with spread of stars; how the unlisted diffuse ones turn.

## 4. Galaxies
ALFALFA code 1, ordinary mass (stars + 1.33 hydrogen) 10^8.7 to 10^9.6, 25 to 130 Mpc, signal to noise 6.5 up, no other ALFALFA source or atlas galaxy within 350 kpc and 500 km/s.
- **U**, the listed diffuse: 92 of Leisman et al.'s 115.
- **O**, the others: 2,440 (Zhou et al.'s diffuse galaxies taken out).
- **OS**, those of O with a size in the Siena atlas: 889. Spread of stars = mean r light per area inside the half-light ellipse, laid flat with the long axis, so that tilt does not enter. U: from RAW10's own images (79).

## 5. The model, the same for every group
- The law's curve for each galaxy from its own stars and gas (LWT1's builder; gas layout of the SPARC galaxies nearest in mass and gas share), made into a line, read at half its peak.
- Speed seen over speed of the law = level + slopes x (gas share, mass, spread of stars) + a spread between galaxies.
- Tilts: averaged over, weighed by the axis ratio seen, with free thickness, free error of shape and a free preference for round or flat ones. A share of the gas discs may lie at a tilt of its own (free). The gas's own motion 8 +- 1.5 km/s. A few strays. The chance to be found at signal to noise 6.5.
- Every group has its own nuisances. Nothing is carried over from HBM.

## 6. The two readings, all numbers log10 of speed seen over the law's
1. **Gas share.** The line of O in gas share and mass, read at U's mean gas share and mass. Gap = U's level less that.
2. **Spread of stars beside gas share.** The plane of OS in gas share, mass and spread of stars, read at U's mean place.

The error is U's and the line's own, with 0.03 for what cannot cancel (half-peak widths of faint lines read low by 0.01 to 0.05, shapes, flux scale).

| word of a reading | when |
|---|---|
| ON THE LINE | gap less than 2 errors, less than half of U's miss is left, and U misses at all by 2 errors |
| BELOW THE LINE | gap below -2.5 errors |
| CANNOT TELL | else |

| lane word | gas share | with spread of stars |
|---|---|---|
| ONE LINE IN GAS SHARE | ON | any |
| NOT GAS SHARE BUT SPREAD OF STARS | BELOW | ON |
| TWO PUZZLES | BELOW | BELOW |
| NOT GAS SHARE; SPREAD OF STARS CANNOT TELL | BELOW | CANNOT TELL |
| CANNOT TELL | CANNOT TELL | any |

**FRAGILE** if a voting row changes the lane word. Fifteen voting rows: axis ratios from own images and the atlas; others with company; signal to noise 10 up; beyond 60 Mpc; axis ratio below 0.7; best SDSS pictures; gas's own motion 6 or 11 km/s; no pressure support; all gas discs lie with the stars; star discs thin (0.2) or thick (0.4); widths at 20 per cent; no weight for being found.

**Shown, no vote:** Zhou et al.'s galaxies in place of the listed ones (only 16 in this box); the level of the others that are as diffuse as the listed ones (24.3 mag up, 1.5 kpc up) and of those with bright discs; slopes among the listed ones.

A second program is written blind to the first. If the two differ on the lane word, it is NOT REPEATED.

## 7. Power on made-up skies (`dfe1_rules.out`)
Real masses, sizes and noise; made-up speeds, tilts, shapes and nuisances, and an error of 0.03 common to all diffuse ones. 36 skies canonical, 12 alt (48 together below; O and OS thinned to 450). The line at 2.5 errors was set after a trial of six skies and before these.

| made-up world | gas share: on / below / cannot tell | with spread of stars | lane word |
|---|---|---|---|
| one line in gas share through both | 8 / 0 / 0 | 8 / 0 / 0 | ONE LINE IN GAS SHARE 8 of 8 |
| others on the law, diffuse 0.17 low | 0 / 7 / 1 | 0 / 7 / 1 | TWO PUZZLES 7, CANNOT TELL 1 |
| others with GSH1's trend, diffuse 0.17 low | 1 / 4 / 3 | 2 / 5 / 1 | TWO PUZZLES 4, CANNOT TELL 3, ONE LINE 1 |
| one line in spread of stars through both | 2 / 3 / 3 | 7 / 0 / 1 | SPREAD OF STARS 3, CANNOT TELL 3, ONE LINE IN GAS SHARE 2 |
| spread of stars makes half the miss | 0 / 8 / 0 | 5 / 3 / 0 | SPREAD OF STARS 5, TWO PUZZLES 3 |
| everything on the law | 0 / 0 / 8 | 0 / 0 / 8 | CANNOT TELL 8 |

- Gaps come back within 0.012 with a spread of 0.027 to 0.035; the error quoted is 0.041 to 0.044. Planted slopes come back.
- **Weak side:** a true line in spread of stars is called a line in gas share in 2 of 8, since diffuse galaxies hold more gas. And ON for the second reading may hide a cause that makes only half. If either word falls, the sizes are quoted beside it.

## 8. What each word would mean
- **ONE LINE IN GAS SHARE:** the two puzzles are one. Whatever makes ordinary gas-rich discs lag makes the diffuse ones lag, and it must grow to that size.
- **NOT GAS SHARE BUT SPREAD OF STARS:** it is not what a galaxy is made of but how thinly its stars lie. Then the gas-share puzzle itself should be looked at again with that trait.
- **TWO PUZZLES:** galaxies of the same star mass, gas mass and spread turn at different speeds. No law and no halo recipe that reads only these can hold both, and the listed diffuse galaxies are special in a way the pictures do not show, or their speeds are misread in a way that the others' are not.
- No word here is a win for the law or for ordinary halos: at equal star and gas mass both give equal speeds.

DFE1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
