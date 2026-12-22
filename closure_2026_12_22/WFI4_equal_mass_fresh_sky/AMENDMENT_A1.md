# WFI4 amendment A1: three faults found in the rehearsal, repaired before the fresh sky is read

2026-12-22. Committed after the old sky was read and before any companion speed of the fresh sky was read by this program. The words and their lines are unchanged. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The old sky (SDSS galaxies inside DESI's area) read f = 0.84 +- 0.04, where DESI's catalogue had given about 1.0 for much the same galaxies. Looking for the reason with places and star masses alone:

| fault | found | repair |
|---|---|---|
| star masses | heavy blue galaxies sat 0.13 to 0.24 dex below DESI's (`wfi4_why.out`) | SDSS masses put on DESI's repaired scale by matching the distributions of the same galaxies, by colour and shell (`wfi4_scale.py`); left over: 0.02 dex for red, 0.04 for blue |
| number per volume | SDSS has 81 to 91 per cent of DESI's galaxies here, fewest at the heavy end, not 94: the box was matched to too heavy halos | number per volume from DESI's repaired catalogue, area 2720 (bracket 2600 to 3000) |
| neighbours lost | assumed 65 of 100 close pairs and 2 in 100 anywhere | measured (`wfi4_loss.py`): beyond 55 arcsec SDSS has 0.89 to 0.91 of them at every distance, inside 0.52 to 0.60. In the box: 55 of 100 close pairs lose a member, 10.5 in 100 are lost anywhere |

**Is the program itself right?** Fed with DESI's own galaxies at WFI2's settings it gives 1.008 +- 0.018, where WFI2's two programs had 1.02 and, without weights, 0.99. With one distance scale 0.953 (no weights for crowded hosts, which add 0.04 to 0.06 in DESI). In these nearer shells DESI's galaxies give 0.91 +- 0.04 (`wfi4_why4.out`).

**Old sky after the repairs: 0.90 +- 0.04.** The repairs moved it by +0.05 and were not chosen by that number; each was measured on places and masses. A row runs the first scale, numbers and losses again.

The second program had started from the first page. It is told of this amendment, not of any number for the fresh sky.

Termination line: WFI4 amendment A1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
