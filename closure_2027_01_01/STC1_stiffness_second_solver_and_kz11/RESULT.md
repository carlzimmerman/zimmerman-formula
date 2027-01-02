# STC1 result: a second, independent program reproduces STF1B's stiffness-length numbers near the Sun to better than 0.2 %, and the vertical pull at 1.0 to 1.1 kpc meets 4 or 5 of 6 teams on every working layout. CONFIRMED on both footings

2027-01-02. [Frozen page](FROZEN_CRITERIA.md) 9e2e21f1e5, committed alone before any program or number; sha256
`632ecae8b9a580717a9f4fb191ec45cac09ad3d3e2e17ff6b373767bf4aefaa0`. [Departures](DEPARTURES.md) D0 (declared: two
development runs seen, solver speed settings), D1 (a bug in known answer C6's arithmetic, fixed, line unchanged, all jobs
rerun), D2 (sabotage SB3 capped at 10 Newton steps, operational), D3 (clerical). **Not blind; information only:** every
measurement is public and was seen. This lane adopts nothing and moves no gate word. The stiffness term is POSTULATED
and its length FITTED (STF1B); kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt, never pooled. Cold dark energy,
never a particle.

## The words (frozen section 4)

| | canonical | alt |
|---|---|---|
| **word** | **CONFIRMED** (1.1-kpc line holds on 4 of 4 layouts inside all windows) | **CONFIRMED** (4 of 4) |
| programs agree (all four layouts; with and without the stiffness; K_z(1.1) too) | yes; largest miss 0.14 % | yes; largest miss 0.14 % |
| program 2 puts the layout inside all four A3 windows | 4 of 4 | 4 of 4 |
| teams agreeing within 2 sigma at 1.0 to 1.1 kpc, per layout | 5, 5, 5, 5 | 5, 4, 5, 4 |
| teams in tension (> 3 sigma on all their points) | T4 only (Bienayme 2014, 1.0 kpc, 68.5 +- 1.0) | T4 only |
| known answers C1 to C7 | all PASS | all PASS |
| sabotages SB1 to SB5 | all bite | all bite |

## Agreement table (program 2 = this lane's cylindrical Newton-Krylov solver; program 1 = STF1B A3 as printed)

| footing | layout (Rd1, s, b) | AQUAL Phi400 P2 / P1 | stiff Phi400 P2 / P1 | KZ0.35 P2 / P1 | v_c(R0) P2 / P1 | v_c(12), v_c(16) P2 | K_z(1.1)/2piG P2 / P1 |
|---|---|---|---|---|---|---|---|
| canonical | 2.50, 1.00, 2.0 | 382.1 / 381.9 | 306.9 / 306.8 | 45.21 / 45.2 | 227.19 / 227.2 | 216.53, 207.70 | 80.03 / 80.02 |
| canonical | 2.15, 1.15, 1.0 | 370.0 / 369.7 | 298.9 / 298.8 | 44.11 / 44.1 | 228.13 / 228.1 | 215.21, 205.59 | 79.10 / 79.09 |
| canonical | 2.15, 1.15, 1.5 | 369.1 / 368.8 | 300.7 / 300.5 | 44.40 / 44.4 | 233.80 / 233.8 | 219.64, 209.49 | 80.16 / 80.15 |
| canonical | 2.15, 1.15, 2.0 | 368.5 / 368.3 | 302.6 / 302.4 | 44.71 / 44.7 | 239.30 / 239.3 | 223.95, 213.26 | 81.27 / 81.26 |
| alt | 2.50, 1.00, 1.5 | 402.2 / 401.9 | 311.2 / 311.0 | 45.89 / 45.9 | 226.13 / 226.1 | 218.03, 210.46 | 81.64 / 81.63 |
| alt | 2.50, 1.00, 2.0 | 400.1 / 399.8 | 312.7 / 312.5 | 46.13 / 46.1 | 232.04 / 232.0 | 222.60, 214.47 | 82.61 / 82.60 |
| alt | 2.15, 1.15, 1.0 | 387.2 / 387.0 | 304.7 / 304.5 | 45.04 / 45.0 | 232.98 / 233.0 | 221.28, 212.36 | 81.69 / 81.68 |
| alt | 2.15, 1.15, 1.5 | 385.9 / 385.6 | 306.3 / 306.2 | 45.31 / 45.3 | 238.65 / 238.7 | 225.74, 216.30 | 82.72 / 82.71 |

Lines: Phi400 and KZ0.35 within 2 %, v_c within 1 %, K_z(1.1) within 2 %. Largest misses: AQUAL Phi400 +0.08 %, KZ0.35
+0.14 %, stiff Phi400 +0.06 %, v_c 0.03 %, K_z(1.1) 0.02 %. The tight information line (2.0 km^2/s^2 and 0.9 Msun/pc^2)
also holds on all eight. l from program 2's own mass in the box equals STF1B's to 4 figures (1.0329 to 1.1121 kpc).
Known answer C1 (l = 0 on RSV1's (2.15, 1.0, 2.0)): Phi400 343.75 / 359.67 against 343.5 / 359.4 (+0.07 / +0.08 %),
v_c 232.80 / 238.10 against 232.8 / 238.1.

## The pull at 1.0 to 1.1 kpc against six teams (program 2; program 1 gives the same n to 0.1)

n per measurement (* = scored with the true column ST by MPD4's rule); canonical (2.15, 1.15, 1.0) / alt (2.15, 1.15, 1.0):

| team | measurement | canonical: model, n | alt: model, n |
|---|---|---|---|
| T1 Kuijken & Gilmore 1991 | KZ(1.1) 71 +- 6 | 79.1, +1.4 | 81.7, +1.8 |
| T2 Holmberg & Flynn 2004 | SR(1.1) 74 +- 6 | 73.8*, -0.0 | 77.2*, +0.5 |
| T3 Zhang 2013; Bovy & Rix 2013 | KZ(1.0) 67 +- 6; SR(1.1) 68 +- 4 | 76.1, +1.5; 73.8*, +1.5 | 78.5, +1.9; 77.2*, +2.3 |
| T4 Bienayme 2014 | KZ(1.0) 68.5 +- 1.0 | 76.1, **+7.6** | 78.5, **+10.0** |
| T5 Xia 2016; Guo 2020 | KZ(1.0) 78.7 +3.9/-4.7; 74.7 +- 1.4 | -0.6; +1.0 | -0.0; +2.7 |
| T6 Horta 2024 | SR(1.1) 72 +6/-9 | 73.8*, +0.3 | 77.2*, +0.9 |

Across the eight layouts K_z(1.1)/2piG is 79.1 to 81.3 (canonical) and 81.6 to 82.7 (alt); the true column within
1.1 kpc, 73.2 to 75.9 and 76.9 to 79.7, of which stars and gas 48.2 to 50.3 and cold charge 25 to 30 (direct column
equals the Gauss column to 0.01, check C7). The model sits at the upper edge of the 1-kpc measurements: above every
central value except Xia's, inside 2 sigma of the wide-error teams, and far above Bienayme 2014's formal +- 1.0 (the one
team in tension on every layout, on both footings), +1.0 to +3.4 sigma above Guo 2020.
**For comparison, the same layouts without the stiffness (l = 0, the flattened shape of the action at rest) fail the
1.1-kpc line on every layout:** K_z(1.1) 87.8 to 89.7 / 92.0 to 93.3, 0 to 3 teams agreeing, 2 to 4 teams in tension.

## Information (not graded): 0.35 to 0.8 kpc

- Bienayme 2014 KZ(0.35) 44.2: model 44.1 to 45.2 / 45.0 to 46.1 (n -0.0 to +0.8). Holmberg & Flynn SR(0.8) 65 +- 6:
  64.1 to 67.2 / 66.9 to 69.7 (n -0.1 to +0.8). These agree.
- **Li & Widrow 2021 Phi(0.5) = 376.1 +- 4.6 km^2/s^2: model 437.8 to 448.9 / 446.7 to 457.8, n +13 to +18.** Li &
  Widrow 2022 KZ(0.5) 48.8 +- 0.4 (global fitted model): 54.6 to 57.1, n +15 to +21. Bienayme 2024 KZ(0.5) 45.4 (5 %
  nominal): n +4.0 to +5.1. So at 0.5 kpc the equilibrium-model teams want much less pull than the candidate gives, while
  Widmark's Phi(400 pc) and Bienayme 2014's 0.35 kpc point are met. NPL1 already found Widmark and Li & Widrow mutually
  inconsistent at the 10-sigma level of their printed errors; a candidate tuned to Widmark cannot meet Li & Widrow.
  This is not in any frozen line; it is the sharpest open tension for STF1B near the plane.

## Checks

| check | result |
|---|---|
| C1 l = 0 on RSV1's layout | +0.07 / +0.08 % (Phi400), 0.00 % (v_c): PASS |
| C2 Newton exponential disc against the Hankel formula, K_z(0.35), K_z(1.1) | -0.03 %, +0.00 %: PASS |
| C3 Helmholtz smoother on a point mass, r = 1, 2, 5 kpc; charge | -0.02, -0.00, +0.00 %; 1e-14: PASS |
| C4 far field, Plummer 6e10 at 30, 60, 100 kpc, both footings | +0.01 to +0.02 %: PASS |
| C5 grid 1.5 times finer; box 800 kpc | 0.034 %; 0.0001 % (both footings): PASS |
| C6 units | 27.023: PASS (after D1) |
| C7 one more Newton step; ST against the direct column | < 1e-5 on all eight; < 1 %: PASS |
| SB1 l = 0 | Phi400 368.5 to 402.2, off the P-line on all eight: bites |
| SB2 l x 3 | Phi400 -6.6 to -8.3 %, v_c -4 to -5 %: agreement fails on all eight: bites |
| SB3 wrong sign of the gradient term | no convergence in 10 steps, v_c off by 13 to 31 %: bites |
| SB4 a0 doubled | C1 off by +20 / +21 %: bites |
| SB5 2 G for 2 pi G | C6 8.60; every team in tension: bites |

## What it means (no vote; Carl decides)

- STF1B's A3 numbers are **not an artefact of its program**: a cylindrical-grid, Newton-Krylov program with a different
  box and boundary treatment, written from the equations, gives the same Phi400, K_z and rotation speeds to 0.1 %, at
  l = 0 and with the stiffness. STF1B's open item "second, independent program" is closed.
- **At 1.0 to 1.1 kpc the candidate is consistent** with five of six teams (four on two alt layouts) and in tension with
  one (Bienayme 2014's 1-kpc point with its formal +- 1.0), where the unstiffened flattened shape fails. It sits high:
  79 to 83 against central values of 67 to 79.
- What this does not change: the term is POSTULATED, l_MW = 1.0 kpc FITTED on the same near-Sun data, the sqrt(M_b)
  growth put in by hand (no derivation attempted here), satellites untouched, at rest only. And Li & Widrow's Phi(0.5)
  is missed by 13 to 18 sigma (information).

## Tags

- COMPUTED (`stc1.py` program 2, `stc1_p1.py` program 1 read-outs with STF1B's solver unchanged, `stc1_grade.py` words;
  sha256 in `SHA256SUMS`): every number. POSTULATED: the stiffness term (STF1B). FITTED: l_MW = 1.0 kpc, kappa = 1/2,
  5.41, L*. Quoted (MPD4, NPL1): every measurement. No Lean file; no theorem claimed.

## Open

- The tension with Li & Widrow at 0.5 kpc (and with Bienayme 2014's 1-kpc formal error) is the next thing to settle,
  with the Widmark / Li & Widrow disagreement itself (NPL1).
- The sqrt(M_b) scaling of l is still not derived (STF1B section 2); SPARC, small galaxies and satellites were not
  rechecked by a second program (spherical estimates in STF1B).

## Files

[`FROZEN_CRITERIA.md`](FROZEN_CRITERIA.md), [`DEPARTURES.md`](DEPARTURES.md), `stc1.py`, `stc1_p1.py`, `stc1_grade.py`,
`run_all.sh`, `stc1_checks_{none,SB4,SB5}.{out,json}`, `stc1_main_{canonical,alt}_{none,SB1,SB2,SB3,SB5}.{out,json}`,
`stc1_c5_canonical_alt.out`, `stc1_c5_{canonical,alt}.json`, `stc1_p1_{canonical,alt}.{out,json}`,
`stc1_grade.{out,json}`, `SHA256SUMS`.
