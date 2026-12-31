# SFD1 result: can a cut by surface density (size at fixed depth) make the ultra-diffuse galaxies slow and leave SPARC on the law?

31 December 2026. Rules `FROZEN_CRITERIA.md` (committed alone first). No departures. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle. One program, not blind.

## Word: NO THRESHOLD DOES BOTH

Known answers hold (DDO 154 Sigma_b 3.303 Msun/pc^2; the dwarf bin is OSS1's 35). The mutation moves only the ultra-diffuse galaxies (their Sigma_b in the cut divided by 30), and it turns the word to ONE THRESHOLD DOES BOTH at log Sigma_c -0.85 to -0.20, as it must.

## Why

The two samples are too close in surface density. Median Sigma_b inside the outermost radius is **5.0 Msun/pc^2 for the 203 ultra-diffuse galaxies, 9.0 for the 35 SPARC dwarfs of the same depth, 13.1 for all 153 SPARC discs**: less than a factor of 2 apart. Yet the galaxies miss the law by about 0.37 dex and the dwarfs sit on it (-0.045).

| log Sigma_c | ultra-diffuse, model | dwarfs, observed over model | all SPARC |
|---|---|---|---|
| +0.50 | -0.180 | +0.072 | +0.026 |
| +0.75 | **-0.270** (in range) | +0.128 | +0.075 |
| +1.00 | -0.380 | +0.209 | +0.128 |
| +1.25 | -0.498 | +0.314 | +0.209 |

The galaxies enter HBM1's range [-0.53, -0.22] at log Sigma_c = +0.75, where the dwarfs already leave the law by 0.13. Bringing the galaxies to their best reading (-0.37) costs the dwarfs 0.2 dex.

## Rows, no vote

| row | result |
|---|---|
| n = 1/2 | none |
| **n = 2 (a sharper cut)** | **one point, log Sigma_c = +0.70: galaxies -0.251 (0.03 inside the range's shallow end), dwarfs +0.061, all SPARC +0.023** |
| a0 = 0.94e-10 | none |
| SPARC quality 1 (15 dwarfs) | none |

The one passing row needs a sharper cut than the vote, passes at a single step of the scan, and only at the shallow end of the galaxies' range, far from their best reading. Quote as: a very sharp threshold near 5 Msun/pc^2 can just touch both, a smooth one cannot.

## What it means, with OSS1

Neither depth (OSS1) nor size at fixed depth (here) separates the gas-rich ultra-diffuse galaxies from SPARC dwarfs by a smooth rule. In what was measured the two samples look alike, yet their pulls differ by 0.4 dex. What sets them apart is how they are measured. The ultra-diffuse galaxies are read from single line widths at the gas radius, with their tilt taken from the stars; the SPARC discs have full curves with their tilt fitted. HBM1 already found that published widths of faint lines read slow. This does not show that the miss is in the measurement. It shows that no smooth physical rule of depth or size, of the kind tried here, takes it away.

## Limits

- Sigma is measured inside different radii: SPARC's last point is often far out on a long curve, the galaxies' is the gas radius from one width.
- One family of cut (f = 1 / (1 + (Sigma_c / Sigma)^n)); a cut on another quantity (gas fraction, how the galaxy was found, its environment) is untested.
- Not blind; says nothing about form B or the rest of the proposal.

## Files

`sfd1.py` → `sfd1.out` (scan and rows), `sfd1_mutate.out` (mutation). Reads its samples through OSS1's program.
