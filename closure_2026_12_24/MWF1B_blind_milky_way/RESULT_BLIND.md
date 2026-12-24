# MWF1B: the blind second program for MWF1

2026-12-24. Written from MWF1's criteria page, section 1 of CRD1's page, the 43 rows and the ordinary matter's definitions only. Nothing of the first program was opened or seen. Moves no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled.

## Words

| | word | chi-square | speeds | pulls | priors | p | disc length, column, bulge (1e10), gas | speeds at the Sun, 20, 50 kpc | minus the halo: raw / after 2 x 3.8 |
|---|---|---|---|---|---|---|---|---|---|
| calm-charge form, canonical | **FAILS** (by a hair) | 66.9 | 10.7 | 40.0 | 16.3 | 0.024 | 1.80, 24.1, 1.83, 0.74 | 234.5, 198.6, 184.1 | +27.6 / +19.9, halo FAR AHEAD |
| calm-charge form, alt | **FAILS** (by a hair) | 65.0 | 5.9 | 40.6 | 18.5 | 0.034 | 1.83, 23.4, 1.74, 0.68 | 234.4, 202.0, 189.0 | +25.6 / +18.0, halo FAR AHEAD |
| round reading, canonical | STRAINED | 43.9 | 6.3 | 36.0 | 1.6 | 0.56 | 1.99, 33.3, 1.35, 1.04 | 235.6, 201.9, 186.5 | +4.5 / -3.2, LEVEL |
| round reading, alt | ONE MILKY WAY DOES IT | 41.5 | 2.7 | 37.3 | 1.5 | 0.66 | 2.03, 33.8, 1.14, 1.02 | 235.7, 206.0, 192.0 | +2.2 / -5.5, LEVEL |
| ordinary halo | ONE MILKY WAY DOES IT | 39.4 | 2.0 | 35.6 | 1.8 | 0.71 | 1.97, 33.4, 1.21, 0.98; log M200 12.10, c 8.8 | 235.1, 208.0, 197.7 | |
| ordinary matter alone | FAILS | 344.9 | 265.0 | 53.7 | 26.3 | 2e-47 | 1.58, 24.4, 2.55, 1.30 | 237.2, 153.0, 97.0 | |

**What makes it fail.** Not the total chi-square. One number is just past 3 errors: canonical, the speed at 20 kpc (3.26 errors low; the star column is 2.99 low too); alt, the star column (3.22 errors low). Holding everything inside 3 errors costs only 0.8 (canonical) and 0.1 (alt) in chi-square, so FAILS and STRAINED cannot be told apart by the data. ONE MILKY WAY DOES IT is out of reach: with everything inside 2 errors the best p is 3e-6 canonical and 0.009 alt (alt misses 0.01 narrowly). The robust statement is the gap to the halo, 26 to 28.

**Where the strain sits.** The exact form wants a quarter fewer stars at the Sun and 26 to 32 per cent less gas, so as not to pull too hard above the disc, then a short disc and a heavy bulge to keep the speed. Pull at the Sun at the best fit: 72.1 / 72.6 against 66.4 +- 2.2. Speeds dropped: chi-square 49.4 / 54.2. Pulls dropped: 6.9 / 3.2.

## FRAGILE rows

| row | exact canonical | exact alt | round canonical | round alt | halo |
|---|---|---|---|---|---|
| main | FAILS | FAILS | STRAINED | ONE | ONE |
| disc length 2.64 +- 0.13 | FAILS | FAILS | STRAINED | **STRAINED** | **STRAINED** |
| column +- 2.1 | FAILS | FAILS | STRAINED | ONE | ONE |
| bulge 1.56 +- 0.3 | FAILS | FAILS | STRAINED | ONE | ONE |
| bulge 0.70 +- 0.1 | FAILS | FAILS | STRAINED | ONE | ONE |
| 5 per cent, in quadrature | FAILS | FAILS | STRAINED | ONE | ONE |
| 5 per cent, straight sum | FAILS | **STRAINED** | STRAINED | ONE | ONE |
| Monari's speed 230.8 +- 3.2 | FAILS | FAILS (column 3.0 low, on the edge) | STRAINED | ONE | ONE |
| eps 0 | FAILS | FAILS | STRAINED | ONE | ONE |

So the calm-charge form's canonical word is not FRAGILE by the page's rows; alt is FRAGILE only if "added" means a straight sum. The round alt word is FRAGILE to the disc length. The halo stays FAR AHEAD of the exact form in every row. (Round alt goes from LEVEL to AHEAD of the halo, 7.9 and 6.6, in the disc-length and straight-sum rows.)

## Extra: a mix, share w exact and 1 - w round, matter refitted

| w | 0 | 0.25 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|
| canonical | 43.9 STRAINED | 46.9 STRAINED | 52.3 STRAINED | 59.3 FAILS | 66.9 FAILS |
| alt | 41.5 ONE | 43.5 ONE | 49.0 ONE | 56.5 STRAINED | 65.0 FAILS |

(The mix is linear in speed squared and in pull.)

## Checks

- Plummer ball against the plain law: 0.01 per cent in speed. Razor-thin Kuzmin disc, where the plain law is exact above the disc for any mu: speeds within 0.13 per cent, pulls within 0.05 per cent.
- Grid step halved: speeds move 0.006 per cent, pulls 0.03 per cent. Outer edge 500 to 1000 kpc: no change.
- Table (120 solves per footing and eps) against 20 held-out points: worst 0.09 per cent in speed, 1.5 per cent in pull (at the corners of the design; table_check.out). Against a direct solve at each best fit: speeds 0.01 per cent, pulls 0.26 per cent, chi-square 67.4 / 65.5 instead of 66.9 / 65.0.
- McMillan's ordinary matter: 215.7 / 220.9 km/s at the Sun, inside CRD1's printed ranges 207 to 224 / 213 to 229.
- **Not met: known answer 2.** 43 pulls alone, column 33.06, eps 0, best disc length: 69.0 / 70.5 canonical (page 72.9 / 70.1) and 89.7 / 90.3 alt (page 92.4 / 91.6), at 2.35 / 2.49 and 2.55 / 2.72 kpc. Three of the four are more than 1.0 lower than the page. The page does not give RKZ5's grid of disc lengths, and I minimised freely, so part of this may be the grid; I could not settle it. It is far too small to change the gap to the halo.
- Known answer 4, planted: 90 / 94 of 100 (canonical / alt) with the prior centres left at the truth; 84 / 89 when the prior centres are scattered too. Worlds made with the halo are read as ONE MILKY WAY DOES IT by the exact form 2 / 4 times in 100.
- In the disc-length row the bulge ran to the table's edge; refitted with direct solves: 90.3 / 86.2, still FAILS.

## Unclear on the page, and how I read it

1. "5 per cent added to each pull's error": 5 per cent of the measured pull. Both quadrature and straight sum are given; the alt word depends on it.
2. The halo's "3.8 for each number of its own": I charge two numbers, 7.7, though the concentration has a prior. With one number the gap is 3.8 larger. No main word for the exact form changes.
3. "No prior more than 2 errors off" includes the halo's concentration.
4. Known answer 4 does not say whether prior centres are scattered.
5. Not done: the pulsars and the local density (no vote).

Files: field.py (solver), checks.py, table.py, fit.py, run.py, extra.py, and their .out files.

Termination line: MWF1B; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
