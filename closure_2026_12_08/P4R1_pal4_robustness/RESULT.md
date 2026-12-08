# P4R1 RESULT: Pal 4's rejection of the unscreened law is NOT ROBUST (both footings)

| footing | word | deciding cell |
|---|---|---|
| canonical | **NOT ROBUST** | justified corner: Delta **-0.92**, p_R 0.325, FORM B CONSISTENT |
| alt | **NOT ROBUST** | justified corner: Delta **-0.62**, p_R 0.253, FORM B CONSISTENT |

Run, files and status:
- **Criteria:** `P4R1_CRITERIA.md`, committed alone first (origin 4acbbddcdf). Inputs and survey are in `P4R1_INPUTS.md`.
- **Code:** `p4r1.py` (origin bbb67bffc5) and the D1 fix. PAL1 is pinned at 3dfe052207 by sha256 and exec'd read-only.
- **Run of record:** run 2 (`p4r1.out`, `p4r1.json`). Run 1 crashed at the corner (`run1_crash.out`); see D1 in
  `DEPARTURES.md`.
- **Checks:** 5 / 5 pass, 879 s. **MUTATE bites.** **Lean:** exit 0; the mutant exits 1.
- kappa = 1/2 and 5.41 are FITTED. The footings are not pooled. **Adopts nothing; changes no gate word.**

## What the word means
- Pal 4 rejects the unscreened law (L* = 0, the law nu = 1/2 + sqrt(1/4 + 1/y) with the external field and no screen) in
  every justified cell taken one factor at a time. Every such cell reads NEWTON PREFERRED.
- It does not reject the law when the justified choices are combined. The frozen corner sets every factor to its
  least-rejecting justified level:
  - dataset D-24, Frank 2012 with Star 12 kept (1.15 ± 0.20, N 24);
  - prior P2, Baumgardt's measured MF slope via CFG332 (Ups 0.60);
  - E_hi;
  - s 1.3;
  - binary periods from Raghavan 2010.
- In that corner the unscreened law fits as well as Newton, or slightly better.
- So the rejection rests on choices the record cannot fix from the data. These are Pal 4's M/L and whether its one detected
  binary stays in the sample.

## Pal 4, L* = 0 cells: Delta = chi2(law) − chi2(Newton) (canonical / alt)

| cell | J? | Delta | p_R | word |
|---|---|---|---|---|
| central (D-B, P1 1.6, f_b 0.3, E_mid, s 1, DM91) | J | +15.09 / +17.08 | 0.000 / 0.000 | NEWTON PREFERRED |
| P0 Frank star counts (Ups 1.62) | J | +15.95 / +18.16 | 0.000 | NEWTON PREFERRED |
| P2 MF slope, K branch (Ups 0.60) | J | **+5.66 / +6.48** | 0.009 / 0.006 | NEWTON PREFERRED |
| P3 MF slope, S branch (Ups 0.67) | J | +6.38 / +7.26 | 0.006 / 0.004 | NEWTON PREFERRED |
| P4K Frank slope, K (Ups 0.94) | J | +9.11 / +10.26 | 0.002 / 0.001 | NEWTON PREFERRED |
| P4S Frank slope, S (Ups 1.19) | J | +11.00 / +12.33 | 0.001 / 0.000 | NEWTON PREFERRED |
| f_b 0.5 | J | +15.17 / +17.09 | 0.000 | NEWTON PREFERRED |
| periods R10 (Raghavan 2010) | J | +14.53 / +16.26 | 0.000 | NEWTON PREFERRED |
| E_lo | J | +15.98 / +18.21 | 0.000 | NEWTON PREFERRED |
| E_hi | J | +12.85 / +14.63 | 0.000 | NEWTON PREFERRED |
| s 1.3 | J | +11.46 / +12.94 | 0.001 / 0.000 | NEWTON PREFERRED |
| D-P Frank 0.87 ± 0.18 | J | +15.71 / +17.76 | 0.000 | NEWTON PREFERRED |
| D-24 Star 12 kept, 1.15 ± 0.20 | J | +8.63 / +9.86 | 0.003 / 0.002 | NEWTON PREFERRED |
| f_b 0 (stress) | S | +13.10 / +14.55 | 0.000 | NEWTON PREFERRED |
| h 0.2 (stress) | S | +19.95 / +22.38 | 0.000 | NEWTON PREFERRED |
| **corner** (D-24, P2, E_hi, s 1.3, R10) | J | **−0.92 / −0.62** | **0.325 / 0.253** | **FORM B CONSISTENT** |

- In the corner the law predicts 1.26 / 1.33 km/s at Ups 0.60. Newton predicts 0.49 km/s, and the observed value is
  1.15 km/s. That is, at the low MF-slope M/L, Newton's dispersion falls short of the measured value.

## Information (no word)

### The same tally at finite L*
Each L* is screened by Pal 4 in all justified cells: **no** at 0.09, 2.93, 10 and 21.7 pc, on both footings.

| L* (pc) | justified cells not NEWTON PREFERRED |
|---|---|
| 0.09 | 1 / 14 (the corner) |
| 2.93 | 1 / 14 (the corner) |
| 10 | 5 / 14 |
| 21.7 | 14 / 14 |

At L* = 10 pc the central cell still reads +6.43 / +6.74.

### Floor from Pal 4 + NGC 2419 alone (D10's L95 rule; Pal 14 dropped)

| cell | floor, canonical / alt (pc) |
|---|---|
| central | **18.10 / 19.30** (D10 with Pal 14 gave 21.68 / 22.85) |
| P0 | 18.66 / 19.80 |
| f_b 0.5 | 20.57 / 21.70 |
| E_lo / E_hi | 18.70 / 19.81 and 16.74 / 18.25 |
| P4S / P4K | 13.43 / 14.71 and 10.54 / 11.99 |
| s 1.3 | 11.51 / 12.47 |
| D-24 | 10.93 / 12.31 |
| P3 / P2 | 5.54 / 6.55 and **3.83 / 4.66** |
| **corner** | **0 / 0** (AQUAL allowed: Delta chi2 of AQUAL 0.38 / 0.62; Newton 4.98 / 4.96 above the minimum) |
| stress: f_b 0 / h 0.2 | 14.57 / 15.63 and 28.15 / 29.30 |

So:
- The floor's lowest single-factor value is 3.8 / 4.7 pc (P2). This is close to ARA6's loosest-M/L figure (2.93 / 4.40),
  which already included Pal 14.
- In the justified corner the globulars set no floor at all.

### POST-RESULT breakdown (not in the frozen criteria; `p4r1_post.py` / `p4r1_post.out`)
Each subset of the corner's five factors was applied around the central cell.
- **Without P2 (the MF-slope M/L), every combination is NEWTON PREFERRED.** The strongest is D-24 + E_hi + s 1.3 + R10, at
  +4.67 / +5.58.
- **P2 + D-24 alone** reads +1.34, FORM B CONSISTENT (canonical), and +1.91 with p 0.049, NEITHER DESCRIBES THE DATA (alt).
  So the debated Star-12 choice plus the low M/L is enough to stop the rejection.
- **Without D-24** (Star 12 excluded), P2 + E_hi + s 1.3 + R10 reads +1.80, FORM B CONSISTENT (canonical), and +2.42 with
  p 0.048, NEITHER (alt). The rejection still fails, so the word does not hang on Star 12.
- **The load-bearing input is Pal 4's stellar M/L.** Baumgardt's depleted MF slope (−0.34 ± 0.27) gives Ups 0.6, and with
  it the rejection does not survive the other justified choices.
- Frank's star counts (Ups 1.62) and Frank's own MF slope (Ups 0.94 / 1.19) give large single-factor Deltas, +9 to +18.
  Their corners were not graded; this is a stated limit.

## Checks
- **K0:** PAL1 reproduced.
  - Central L*=0 Delta: +15.092 / +17.080, against PAL1's +15.09 / +17.08.
  - L*=25 Delta: +1.776 / +1.819, against +1.78 / +1.82.
  - Sigma tables are identical (0.0), and nu equals UDP1's (0.0).
- **K1, law plant:** Delta −2.72 / −2.87, p_R 0.987.
- **K2, Newton plant (power):** Delta +4.44 / +5.20, NEWTON PREFERRED. At the central cell the 23 velocities can tell Newton
  from the unscreened law, though only just. K7 in PAL1 showed they cannot tell Newton from L* = 25 pc.
- **K3:** the CFG332 route matches exactly (0.0).
- **K4:** RSS 0.698 GB.
- PAL1's slice checks K0-K3 and K5 also pass inside the exec.
- **MUTATE** (the L* 25 table in the unscreened column): central becomes FORM B CONSISTENT on both footings (+1.78 / +1.82).
  All 14 justified cells leave NEWTON PREFERRED, and the lane word reads NOT ROBUST: it **BITES** (`run_mutate.log`,
  `p4r1_MUTATE.*`).
- **Lean:** `P4R1.lean` has 34 theorems: 32 cell words plus 2 lane words, all by `decide`, exit 0. `P4R1_MUTATE.lean` has one
  word flipped and exits 1.

## What it means for G2 / G6 (no gate word changes; the floor and the words are the owner's)
- Pal 14 is out (PAL1, tides). Pal 4's rejection of the unscreened law is now the only globular argument for a screen, and it
  holds only if Pal 4's M/L is near the SPS / star-count value of about 1.6.
- On Baumgardt's measured MF slope, combined with other justified choices, Pal 4 is consistent with no screen. The globular
  floor then drops from about 22 pc to 0 in that corner, and to 18 / 19 pc on the central cell.
- That opens the arithmetic of ARA6's tension: DR4 wanted L* ~ 0.09 pc. Whether that cell is the one to stand on is the
  owner's call. The record's M/L route 2 is itself conditional, since its slopes come from Newtonian N-body fits.
- The empirical fork is now sharp. One new datum would decide it: a multi-epoch velocity set of about 35-40 Pal 4 stars
  (Haghi 2011; Frank 2012) or a direct low-mass star count below 0.5 Msun (Pal 4's true M/L).

## Data survey (detail in `P4R1_INPUTS.md`)
- There is no Pal 4 radial-velocity data after Frank 2012 (arXiv:1205.2693).
- Gaia cannot resolve the internal motions (about 1.8 µas/yr).
- Mass function and segregation: Frank 2012; Zonoozi+2014 (arXiv:1404.5969); Zonoozi+2017 (arXiv:1701.06168);
  Baumgardt catalogue v4.
- Binaries: Raghavan+2010 (arXiv:1007.0414); Milone+2012 (arXiv:1111.0552); Moe+2019 (arXiv:1808.02116).

## Limits
- The design is one factor at a time plus one corner, not a full grid. The criteria graded no other combinations; the
  POST-RESULT section adds the corner's subsets.
- D-24's status as justified was this lane's frozen argument, and the owner may judge it otherwise. The POST-RESULT section
  shows the word does not depend on it.
- The model is isotropic Jeans on the monopole, with Plummer profiles, as in PAL1.
