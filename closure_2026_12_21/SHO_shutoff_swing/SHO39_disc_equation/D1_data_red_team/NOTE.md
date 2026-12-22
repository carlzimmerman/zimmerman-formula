# D1, red team on the data side: ordinary effects at published size do NOT turn a true A = 1 into the measured numbers
A = 1 lands at +0.75 (clean) and +0.60 (beyond) with all of them on, not at -0.2 and -0.9. But the -0.9 beyond two lengths is not solid either: with the same effects taken out of the real curves it is -0.4 to -0.7, and nothing here needs a law on the far side of the round relation.

Set A only. Simulated speeds with truth A, thick gas layer and random motion included, analysed as `s39_try.py` does. Shifts are paired (same noise with and without the effect). Information only; kappa = 1/2 stays FITTED.

## 1. Shift of A per effect (clean / beyond two lengths)
| effect, size, source | truth 1 | truth 0 | real numbers when corrected |
|---|---|---|---|
| none (as quoted) | | | -0.22 / -0.91 |
| **molecular gas**, 7 % of the stars (McGaugh+ 2020, RNAAS) x 1.4, length 0.9 Rd (0810.2556) | **-0.25 / -0.24** | -0.20 / -0.18 | -0.03 / -0.73 |
| molecular gas 16 % (my upper case) | -0.52 / -0.50 | -0.40 / -0.39 | +0.17 / -0.54 |
| **gas beyond the last point**, last density, length R_last/4 (ASSUMED, not published) | **-0.17 / -0.30** | -0.12 / -0.23 | -0.04 to -0.09 / -0.60 to -0.67 |
| **mass-to-light gradient .055** instead of .03 (SHO38 GRADIENT.md) | **-0.23 / -0.19** | -0.15 / -0.17 | -0.12 / -0.91 (one-line `gam`) |
| gradient .005; -.02 (dwarfs) | +0.05 / -0.06; +0.20 / +0.02 | +0.07 / -0.05; +0.20 / +0.03 | gam 0: -0.32 / -0.90 |
| gas layer solved in full, not added at first order | -0.03 / -0.12 | +0.03 / +0.05 | -0.18 / -0.78 |
| gas layer twice as thick | -0.20 / -0.45 | -0.07 / -0.14 | 0.00 / -0.42 |
| helium and metals by mass (McGaugh+ 2020); HI +10 % | +0.02 / +0.03; +0.08 / +0.09 | the same | -0.23 / -0.93; -0.28 / -0.98 |
| stars 1.5 x thicker; half as thick (test range) | +0.06 / +0.06; -0.06 / -0.07 | +0.10 / +0.08; -0.12 / -0.08 | -0.31 / -0.98; -0.09 / -0.83 |
| dispersion 16 to 6 km/s outwards (1810.03616: 12-20 to 5-7) | +0.25 / +0.31 | +0.25 / +0.31 | -0.44 / -1.19 |
| dispersion 8; 12 km/s constant (0903.0183: 10 +- 2) | +0.03 / +0.04; -0.03 / -0.05 | the same | not run |
| curves already corrected for random motion (7) | +0.01 / +0.01 | +0.02 / +0.02 | -0.23 / -0.93 |
| warps, WHISP angles (astro-ph/0207112), random; all face-on | -0.02 / -0.05; -0.08 / -0.22 | the same | points beyond 4.6 Rd out: -0.15 / -0.94 |
| bars 20 % (astro-ph/0311020), random angle; all lowering | +0.08 / 0; +0.40 / 0 | the same | |
| streaming 4.5 % (0810.2116) | +0.03 / +0.01 | +0.02 / +0.01 | |
| corrected curves still half smeared; line of sight through the layer | -0.10 / -0.07; +0.03 / 0.00 | -0.04 / -0.03; +0.02 / +0.01 | -0.20 / -0.91; -0.23 / -0.90 |
| external field .0061 a0 (2207.11069); .02 | +0.01 / -0.02; +0.04 / -0.07 | the same | -0.21 / -0.87; -0.17 / -0.77 |
| distance and inclination errors x 1.5; gradient scatter .05; gas unsmoothed; quasi-linear; ripples .65; alt a0 | at most 0.04, quasi-linear +0.08 beyond | at most 0.02 | |
| disc length x 0.8; x 1.25 | not run | not run | -0.26 / -0.85; -0.16 / -0.89 |

Shifts of fixed effects are known to 0.02, of random ones to 0.07 or better (noise differing per galaxy: 0.11).

**One effect alone** would have to be far off its size (straight-line scaling): molecular gas of about 35 % of the stars for the clean number and 55 % for the outer one, against 7 % published. Nothing else comes close.
**All together, published size** (random motion 14 to 7 km/s): shift -0.40 +- 0.07 / -0.57 +- 0.07. A = 1 reads +0.75 / +0.60. Left to the real numbers: 2.7 and 3.7 total errors.
**Largest honest shift** (one further error of each uncertain size, added in quadrature by hand, 0.37 / 0.39): A = 1 reads +0.38 / +0.21. Left: 2.0 and 4.4 resampling errors.
**Everything pushed the same way** (molecular 16 %, warps all face-on, gradient .055, thin stars, thicker gas, HI -10 %, half the beam left in, gas beyond the edge): A = 1 reads -0.11 / -0.41, 12 sets. So the clean number can be faked, by nine errors that all conspire; the outer one still misses by 1.2 errors. The same stack takes A = 0 to -0.89 / -1.03.
**Real curves with the published set removed**: -0.04 +- 0.31 / -0.68 +- 0.24 (round sizes), +0.08 +- 0.31 / -0.41 +- 0.27 (action's sizes); without UGC 731 +0.34 +- 0.24 / -0.23 +- 0.25. A = 1 stays 2.8 to 3.0 errors away (clean) and 4.9 to 5.2 (beyond) with the action's own sizes.

## 2. The error and the method
- **False alarms** (60 sets each, ripples .65): truth 1 gives -0.21 or lower 0 times, -0.91 or lower 0 times (below 5 per cent each at 95 per cent confidence); means +1.05 / +1.07. Truth 0: 5 of 60 and 0 of 60. So -0.91 is not expected from the round relation either.
- Scatter of simulated sets 0.16 to 0.18 / 0.26 to 0.27; quoted 0.29 / 0.26. The quoted errors are not too small.
- **Hidden bias**: none towards A = 0. Mean offset +0.04 to +0.07. Ripple factor fixed at 1, .65 or .3 moves the real numbers by 0.07 at most.
- **Noise model**: set A prefers size .11, correlation .99 over the adopted .155, .98 by 83 / 95 in -2 ln L. There A = -0.41 / -0.93: worse for the action.
- **Where it comes from**: sharp points alone give +0.77 +- 0.47 / +0.30 +- 0.97; curves corrected for the beam by their authors -0.35 +- 0.36 / -1.09 +- 0.30. The sharp data cannot confirm the outer number.

## 3. Two galaxies by hand (`d1_hand.py`)
- **UGC 731**: 24.7 of the 62 points (61.1 in `s39_try.out`; same fit, another start). HI at 30 arcsec, disc length 38, points every 15 (half a beam). Kinematically lopsided (astro-ph/9811424); a separate H-alpha curve rises more steeply (astro-ph/0201276). No warp mentioned in the parts read. T is -31 to -14 % in speed over the first five points, because gas gives most of the pull and has a central hole.
  NEITHER law fits it: data over round +28 % inside to -20 % outside, over action +78 to -12 %. Extra errors, a beam left in or a 10 % slower inner rise leave 17 to 25 points; a mass-to-light prior of .3 dex leaves 11.
  Without it: clean +0.01 +- 0.24, beyond -0.79 +- 0.24, and **clean inside +0.64 +- 0.33 with the action ahead by 3.5**. One galaxy decides the inner zone.
- **CamB**: observed peak 7 km/s, corrected 20 (astro-ph/0301194). About 90 % of V^2 at the last point is the assumed pressure term, not rotation. Drop it from any test; it favours the action by 4 to 5.
- `DRIFT_TABLE.tsv`: sets A and B by name. Yes in A: CamB, NGC 3741, UGC 4483, NGC 4068, NGC 6789, NGC 7793; probable: UGCA 442. B: NGC 3109 yes; DDO 161, ESO 444-G084 probable. "Unknown" = no statement found, often from a part-read paper.

## 4. The dip near half a disc length (speed at 0.5 against 2.5 lengths, 22 discs up to 65 degrees)
| cause | per cent |
|---|---|
| action's own field | -7.7 |
| mass-to-light .15 dex lower at the centre (no source; the published mean gradient has the other sign) | -5.7 |
| gradient -.02 / .005 instead of .03 | -4.0 / -2.4 |
| dispersion 16 to 6 km/s | -3.5 +- 1.5 (dwarfs) |
| whole / half beam left in every curve | -2.1 +- 1.4 / -1.0 |
| stars 1.5 x thicker | -1.7 |
| line of sight through the gas | -1.3 |
| bars, 60 % of discs, random angles / every disc barred and lowered | -0.8 / -20 |

No single cause of published size gives 14 +- 4. Thicker stars, half the beam, line of sight, dispersion and random bars add to about -8; only with a reversed gradient about -12.

## 5. Print beside the one-time test on set B
1. The result without its three most influential galaxies, and how many galaxies prefer each law (`each` in `F.fit`).
2. The same with noise .11, .99 (`Gx.white(nz=(.11,.99))`), and with `gam` 0 and .055.
3. Class S alone beside class C alone (`cls="S"`, `cls="C"`).

## 6. Faults in the shared tools, and what stays unknown
- `s39_ord.py` counted random motion twice for 7 set-A galaxies (effect 0.02). `F.mock` leaves out the thick layer and random motion that `s39_try.one` puts in: do not pair the two. The layer is added at first order (0.12 beyond for the action). Beyond two lengths the ripple factor is not measured (-0.23 +- 0.30).
- Unknown: gas beyond the last point (0.2 to 0.3 beyond), real molecular profiles, dust in optical curves, how well authors corrected beams, one-sided warps, lopsidedness. The planned set with noise differing per galaxy alone was stopped to save time.

Rerun: `./run_mass.sh; ./run_all.sh; ./run_false.sh; python3 d1_real.py print; python3 d1_run.py print; python3 d1_false.py print; python3 d1_noise.py; python3 d1_drift.py; python3 d1_hand.py; python3 d1_dip.py; python3 d1_all.py`. Every try is in `../parts/trials_D1.tsv`.
