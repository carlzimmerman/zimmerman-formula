# WFI2: do blue and red galaxies that gathered the same on average move their companions at the same speed?

Frozen 2026-12-22, committed alone before any program of the lane is in the repository and before any speed was read for this question. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical, alt) never pooled. "Cold" means cold dark energy, never a particle.

## Why a second test

WFI1 sorted galaxies by their own count of companions. Its word was FOLLOWS THE KIND, but its addendum left a loophole open: one or two companions are a rough tally, and if galaxies are blue BECAUSE little fell in, a blue galaxy with one companion has gathered less than a red one with one.

A class average has no such trouble. Galaxies are sorted here **by star mass and colour only, never by their own count**. The mean number of companions of a class then tells the mean amount that fell in, whatever made its members blue. Two pictures:

- **IN**: speed follows the mean company. A blue class lies on or above the curve that red classes draw in the plane of company and speed.
- **KIND**: blue classes stay on the law with the matter they hold. The heavy ones, whose company says they gathered much, fall below the red curve.

In the simulated catalogue the IN offset of the blue classes is between -0.03 and +0.15 in ln speed for every link between colour and halo tried (none to very strong, and the simulation's own), and the KIND offset of the heaviest class between -0.03 and -0.4 for N 2.0. So the loophole is closed for the heavy classes. Standard cosmology expects IN; an IN outcome does not favour the law.

## Known before freezing

- All of WFI1 and its addendum: widths of blue and red hosts of log star mass 10.7 to 11.4 by their own count. By hand they suggest, for all masses together, an offset near -0.07 in the near sample (toward KIND) and near +0.02 in the far one (toward IN). The split by star mass, the class above 11.2 and the deep sample were not looked at. This is the same sky as WFI1, not an independent one, except the deep sample and the hosts outside 10.7 to 11.4.
- Counts of every class below (hosts, companions, floor, pairs). No speed.
- The simulated star masses are put on DESI's scale by matching the number of galaxies per volume. This was done from counts and gives companion cuts of 9.85, 10.26 and 10.52 in the simulation's own masses; WFI1 had tuned 9.8 and 10.25 by hand.

## Data and selection, the same in both catalogues

DESI DR1 BGS group catalogue v1.0 (its groups and halo masses not used), flags 0 and -1; simulation UniverseMachine DR1 (z 0.19), three lines of sight, 80 per cent kept as measured, star masses mapped to DESI's scale sample by sample.

- Three samples: **near** z 0.02 to 0.09, companions above 9.5; **far** z 0.09 to 0.15, above 10.0; **deep** z 0.15 to 0.20, above 10.3. Red galaxies are complete to these limits (counts per volume against redshift).
- Hosts as in WFI1: no measured galaxy within 1 Mpc and 1500 km/s heavier than the host minus 0.15 dex; no unmeasured brighter target within 300 kpc. Blue: QUIESCENT 0.
- Company of a class: mean number of companions at 30 to 500 kpc within 1500 km/s, less the floor from the ring 700 to 1000 kpc. Speed of a class: Gaussian on a flat floor (WFI1's fit) for all companions at 30 to 300 kpc, every host with weight one.
- Blue classes: log star mass 10.6 to 10.9, 10.9 to 11.2, 11.2 to 11.7, in each sample: nine. Hosts: near 2251, 1113, 259; far 6891, 3423, 887; deep 10659, 5185, 1337. Net company: 0.142, 0.409, 0.822; 0.089, 0.243, 0.449; 0.044, 0.124, 0.304.
- Red curve of a sample: red classes 0.15 dex wide from 10.3 (the last 11.5 to 11.7) with net company above 0.02; ln speed as a quadratic in ln company, weights = numbers of pairs.
- **Offset y** of a blue class: ln of its speed minus the red curve at its own company.

## The scale

For every class the simulation gives two offsets, IN and KIND (companions in the halo of a blue host slowed to the law's pull at their own distance, law fed by N star masses of the host plus the companions' stars; N 2.0 generous, N 1.15 plain). They are computed for colour links of strength 0 to 0.9 (blue = light halo at fixed star mass, four draws each) and drawn as smooth curves (quadratic) against ln(company blue / company red) of the same star mass bin. **The line used is the one at the ratio of company measured on the sky.** So the sky itself says how strong the link is.

**x = 0 on the KIND lines with N 2.0, x = 1 on the IN lines**, fitted to the nine offsets with the full covariance (hosts redrawn: 300 draws of the sky; 40 of the simulation, common to the three samples). x' the same with N 1.15.

| word, for each footing | when |
|---|---|
| **FOLLOWS WHAT FELL IN** | x - 2 err > 0 and x - 2 err < 1 < x + 2 err |
| **FOLLOWS THE KIND** | x + 2 err < 1, x - 2 err < 0 and x' + 2 err' > 0 |
| **BETWEEN THE TWO** | x - 2 err > 0 and x + 2 err < 1 |
| **CANNOT TELL** | both 0 and 1 inside x +- 2 err |
| **MORE THAN WHAT FELL IN** / **LESS THAN THE LAW** | x - 2 err > 1 / x' + 2 err' < 0 |

If the nine do not fit one x (chance below 1 per cent), LINES DO NOT FIT is added.

## Checks (NOT EVALUABLE if 1 or 2 fails)

1. Twins of the real size from the simulation, colour link 0.5, 40 each: IN gets its word in at least 80 per cent and the opposite word in at most 5; the same for KIND with N 2.0.
2. Real colours shuffled within 0.05 dex of star mass: the weighted mean offset is zero within 3 errors of the mean (40 draws).
3. The red classes fit their own curve (chance above 1 per cent); if not, it is said.
4. Company and floor of the red classes, sky against simulation, printed.

## Rows that can make the word FRAGILE (the opposite word, IN against KIND)

The simulation's own colours; margin 0 and 0.3 dex; pairs to 200 and 500 kpc; window 1000 km/s; purer colours (blue also g-r below 0.80, red also above 0.85); blue star masses 0.1 dex up and down; flag 0 only; companions 0.2 dex heavier; each sample left out; the class above 11.2 left out; 20 per cent of the blue hosts really red ones (KIND lines mixed accordingly).

Also printed, no word: the line of "the stronger pull wins" (companions of both colours feel the larger of the law's pull and the simulated halo's) with N 1.15 and 2.0.

A second program written from this file alone by an agent that does not see the result. Differences are given.

Termination line: WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
