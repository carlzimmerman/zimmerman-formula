# LDR1 blind second program: report

2026-12-22. Written from FROZEN_CRITERIA.md, AMENDMENT_A1.md and AMENDMENT_A2.md and the catalogues only; none of the lane's programs, outputs or logs was opened. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. "Cold" means cold dark energy.
**Not blind to:** what the criteria print (KND1's 3.07 / 2.58, the hand list for halos, slopes 1.64 / 1.66) and KND1's result page, read for the method.

**In short.** With the frozen lone rule (by magnitude) the need outruns the held baryons on both footings, slope 1.38 and 1.39 +- 0.12. With the lone rule by star mass, the one the simulation uses, the same program reads IN STEP and LAW'S LADDER. **Every word is FRAGILE, and the lone rule alone turns words 2 and 3.** Neither side should be claimed.

## Method
- Hosts, bins, windows as frozen; star masses on DESI's scale (A1: red d = -0.159 + 0.048 (Mw - 11) - 0.45 (z - 0.1)). Magnitude rule on apparent r. Each companion goes to its nearest lone host.
- N is fitted directly: each pair has its own Gaussian width from the isotropic Jeans equation in the law's field of a point mass N M* of its own host, on a flat floor free in four rings, each host once. Number profile: broken power law (120 kpc) fitted to the floor-free counts, refitted in every draw. 200 host draws.
- W: table 4, 626 red MaNGA galaxies, quadratic in log Sigma_Re and log star mass, Sigma_Re of hosts from SDSS speed (scatter 0.044 dex), square-root mean, scale step +0.037 +0.028 +0.014 +0.006 +0.005 +0.058 dex. C: hosts with a pair, floor from windows at +-6000 km/s, not corrected for unmeasured companions, 25 per cent error added. G = 0.9.

## Main result (magnitude rule)
| bin | hosts / pairs | speed km/s | N canonical | N alt | W can / alt | C | H can / alt | word 1 can / alt |
|---|---|---|---|---|---|---|---|---|
| 10.3-10.6 | 464 / 628 | 131 +- 6 | 3.73 +- 0.75 | 3.12 +- 0.63 | 2.37 / 2.29 (0.11) | 0.06 | 3.33 / 3.25 | OPEN / COVERED |
| 10.6-10.9 | 1335 / 1897 | 142 +- 4 | 2.73 +- 0.29 | 2.28 +- 0.24 | 2.28 / 2.20 (0.08) | 0.07 | 3.26 / 3.18 | COVERED both |
| 10.9-11.1 | 1448 / 2321 | 167 +- 3 | 2.80 +- 0.25 | 2.35 +- 0.21 | 2.15 / 2.08 (0.09) | 0.08 | 3.13 / 3.05 | COVERED both |
| 11.1-11.3 | 1353 / 2591 | 210 +- 6 | 4.00 +- 0.47 | 3.38 +- 0.40 | 2.14 / 2.07 (0.09) | 0.08 | 3.13 / 3.05 | COVERED both |
| 11.3-11.5 | 632 / 1553 | 267 +- 9 | 5.03 +- 0.82 | 4.26 +- 0.71 | 2.07 / 2.00 (0.10) | 0.08 | 3.05 / 2.98 | OPEN / COVERED |
| 11.5-11.8 | 194 / 729 | 351 +- 22 | 8.84 +- 2.12 | 7.60 +- 1.87 | 2.33 / 2.24 (0.24) | 0.09 | 3.32 / 3.23 | SHORT / OPEN |

Error of H: 0.31 to 0.39 of each bin's own, 0.3 common.

| | canonical | alt |
|---|---|---|
| word 1 | COVERED UP TO 11.5 [FRAGILE] | COVERED ALL THE WAY [FRAGILE] |
| word 2 | NEED OUTRUNS [FRAGILE], b 1.38 +- 0.12, a +0.17 +- 0.16 | NEED OUTRUNS [FRAGILE], b 1.39 +- 0.12, a +0.02 +- 0.16 |
| word 3 | ORDINARY HALOS' LADDER [FRAGILE], D +9.1 (line 9), halos p 0.032, law p 0.0008 | CANNOT TELL [FRAGILE], D +8.3 |

## The rows that matter
| | N in the six bins, canonical | b | words 1, 2, 3 (canonical; alt the same unless said) |
|---|---|---|---|
| lone by star mass | 3.11 2.63 3.03 3.25 3.09 4.93 (+- 0.72 0.29 0.25 0.37 0.62 1.54) | 1.18 +- 0.12 | COVERED ALL THE WAY, IN STEP, LAW'S LADDER D -24.6 (alt -24.1; W and C of its own hosts) |
| pairs weighted | 3.65 3.05 3.41 5.70 8.06 18.84 (+- 0.72 0.33 0.25 0.64 1.08 3.48) | 1.70 +- 0.12 | COVERED UP TO 11.1, OUTRUNS, HALOS D +73 |
| simulated hosts (star-mass rule) | 2.32 2.39 3.10 4.80 8.21 17.48 | 1.80 | speeds 111 135 169 219 293 420 km/s; real, same rule: 122 141 169 199 240 312 |

Alt N: star-mass rule 2.60 2.20 2.55 2.75 2.61 4.18; pairs weighted 3.05 2.55 2.87 4.83 6.87 16.53; simulated 1.94 2.00 2.61 4.07 7.03 15.39. IN STEP also in: z below 0.1 (b 1.13), DESI redshifts only (1.22), window 1000 km/s (1.22), gas rising 0.5 to 1.5 (1.23). All other rows (`blind.out`): NEED OUTRUNS. Two-body force not done.

## Mocks and twins
- Before any real speed, 20 sets of 50 to 300 mocks: mean N back within 5 per cent in every bin and footing (0.957 to 1.020); errors cover 64 to 75 per cent. **Fixed on the way:** with fixed pair places the top bin over-covered (85 per cent), because the noise of the number profile was missing from the mocks. With the hosts redrawn it covers 68 per cent (alt 64).
- Twins with the real error sizes: truth law reads IN STEP in 89 to 92 per cent and LAW'S LADDER in 98; truth halos NEED OUTRUNS in 100 and HALOS' LADDER in 99 to 100. Word 1 is a WEAK TEST on the star-mass sample (45 per cent). They assume Gaussian errors in ln N.

## Changed after the real speeds were seen (main fit untouched)
The simulation's sky area went from 2,814 to 3,100 square degrees, because my first estimate was clipped. With the older lanes' 3,833 N_halo is 3.04 2.99 3.71 5.69 10.28 19.62 and canonical word 3 becomes CANNOT TELL (D +6.7). The rows 30-200 and 75-300 kpc were wrong at first (emptied rings steered the profile) and were redone.

## Doubts
1. The lone rule decides. A fifth of the magnitude-lone hosts have a neighbour within 0.5 dex in star mass; at 11.3 to 11.5 they need 13 +- 4 star masses, the rest 3.8 +- 0.7. They look like group centres.
2. Main word 3 sets a magnitude rule (real) against a star-mass rule (simulated). Only the star-mass row is like for like, and it was chosen for that before the speeds were read (A2).
3. Top bin: 194 hosts; those with 8 or more pairs hold 36 per cent of the pairs. W there rests on 17 MaNGA galaxies, and its scale step (+0.058) is the largest.
4. Measured share of targets falls from 0.80 at 300 kpc to 0.65 at 40: the number profile is too shallow, and N is 7 to 9 per cent too low. Corrected, b is 1.41.
5. A flat floor: neighbours that belong to the surroundings may widen the Gaussian, more so in big hosts; a 1000 km/s window lowers the top bin to 6.0.
6. Gas is measured in two bins only and carried to the rest; a rise with mass turns word 2 to IN STEP.
7. Wisconsin star masses: N 1.70 2.19 1.69 2.30 2.68 5.62, W 1.5 to 1.6, b 1.43, NEITHER FITS.
8. The simulation is one model; its top hosts may sit in too heavy halos, which would favour the law in the like-for-like row.
