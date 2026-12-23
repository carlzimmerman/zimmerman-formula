# PAGE for the second program: discs, crowds and company

2026-12-23. Frozen before the second program exists. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Two footings, never pooled: **canonical** a0 = 9.3603e-11, **alt** a0 = 1.1312e-10 m/s^2.

## 0. Rules of blindness
A first program has answered this. You are not told its answer, sign or size. **Do not open** anything in the folder above this one (its FROZEN_CRITERIA.md, programs and outputs), nor `closure_2026_12_22/KMP1*`, `KMP1B*`, any `RESULT.md`, git history, memory folders, `ALL_LANES*`, nor any file under `_external_data/opc1/` except `given/`. If you knew or met anything about the answer, say so on the first line of your report. Write your own code: numpy, scipy, pandas only.

## 1. Files (from the top of the repository)
- `_external_data/opc1/given/radio_fashi.csv` (8,523), `radio_alfalfa.csv` (3,525): discs seen by two radio telescopes. Place, distance D (Mpc), log star mass, log gas mass (helium in), `usual_gas_excess` x, tilt (deg), log speed (km/s, from the line's width, tilt taken out), the ring the speed belongs to (kpc), error of the log gas mass.
- `_external_data/opc1/given/optical.csv` (7,748): discs with a DESI speed V (tilt taken out), error eV, at the fibre's place `Ras` (arcsec along the disc). Edge `sma_sb26`, half-light radius `r_sma50` (arcsec), `g_mag_sb26`, `r_mag_sb26`, `ebv`, `group_mult`, `sersic`, `ba`, tilt `inc`, WISE `flux_w1`, z heliocentric. Values of -1 or below mean missing.
- `_external_data/opc1/given/sdss.npz`: 689,995 SDSS galaxies: ra, dec, z, log star mass.
- `real_research/data/2mrs_catalog.csv`: 2MRS: K magnitude, cz.

## 2. Big neighbours
**Round radio discs (2MRS).** cz moved to the frame of the microwave background (369.8 km/s toward l 264.02, b 48.25), D = cz / 70, kept 5 to 140 Mpc, brighter than M_K = -24. Star mass of a neighbour: -0.4 (M_K - 3.28) - 0.2. The disc's own entry (within 1 arcmin and 300 km/s) is left out everywhere. n = number within 8 Mpc over its mean at like distance (a quadratic in D over the discs used, not below 0.1).
**Round optical discs (SDSS).** Log star mass above 10.75, z below 0.125. Distances comoving, flat, Omega_m 0.3, h 0.7, z in the background's frame. Own entry: within 6 arcsec and 300 km/s. n = number within 8 Mpc over what the mean density of such galaxies puts in the covered share of the ball. Covered: at least 6 SDSS galaxies within 0.6 degrees; mean density = number over covered volume, z 0.02 to 0.115. Use discs with 0.7 of the ball covered.
**y = log10(1 + n)** in both.
**LONE:** no big neighbour heavier than the disc's stars within 1 Mpc across the line of sight and 1,000 km/s. **COMPANION:** one within 0.5 Mpc and 500 km/s. (Optical: distance across = angle times D / (1 + z).)

## 3. Miss of each disc
**Radio.** Discs of 20 to 120 Mpc are used; the clean-up below runs on all discs of a telescope. b = G (1.12 Mstar + 1.28 Mgas) / ring; V^2 = ring (b + sqrt(b^2 + 4 a0 b)) / 2 with b now the pull, G M / ring^2. Star mass error 0.12 dex: average log V over the star mass spread (a shift for the uneven numbers of discs may be left out; say so). Miss = log speed less log V. Taken out by one robust fit (weights fall as 1/|miss| beyond 1.5 spreads): own level and own slope with ordinary mass in each 0.25 dex (level only under 60 discs); x, x^2; tilt and its square; log D to third power; a step at dec 32.375 where both sides are filled. Spread = 1.4826 times the middle absolute miss in that mass step. Cut at 3 spreads; then the mean is taken out within each group of like D (ten steps of equal number) and same side of dec 32.375. Weight 1/spread^2.
**Optical.** `group_mult` 1, sersic below 2, tilt 45 and up, z 0.012 to 0.105, log star mass 8.5 to 11.5, V, eV, `sma_sb26`, `r_sma50` above 0. Star mass (Bell): colour c = (g - 3.214 ebv) - (r - 2.165 ebv) kept in 0 to 1; log Ms = -0.399 + 1.097 c + 0.4 (4.65 - r0 + 5 log10(D_L / 10 pc)). Gas: log(M_HI / Ms) = min(4.7484 - 0.52133 log Ms, 1), times 1.33. Stars in a thin exponential disc, scale length = half-light radius / 1.678; gas in one twice as long; a (1 + a0) law on the pull of both: g = (b + sqrt(b^2 + 4 a0 b)) / 2 at the fibre's place. Miss = log V less log of the law. Taken out, one robust fit with weights 1/((eV / 2.3026 V)^2 + 0.07^2): own level and slope with log Ms in each 0.25 dex (level only under 60), tilt and square, log D to third power, `Ras / sma_sb26` and its square. Cut at 3 spreads.

## 4. Numbers
- **b** = weighted slope of the miss (log speed) on y among LONE discs, the taken-out terms free to move again.
- **s** = step, COMPANION less LONE, those two sets only, with y and the terms in the same fit.
- **a** = slope on y of all discs.
Errors: whole cubes of 40 Mpc drawn again (over several corners), or shuffles among discs of like distance if larger. The two telescopes are joined by 1/error^2, with cubes common to both.
- **P** = join by 1/error^2 of b_radio / (-0.0285) and b_optical / (-0.0096).

Words for P: THE PLACE (P at least 0.5, at least 3 errors from 0), NOT THE PLACE (at most 0.5, at least 3 errors from 1), else CANNOT TELL. For the radio step: A STEP (3 errors below 0), NO STEP (within 2 errors of 0 and at least 2 errors above -0.011), else CANNOT TELL.

## 5. Controls, before any real number
With shuffled misses only, output saved first: (C1) P over 40 shuffles is 0 within 3 errors of its mean; (C2) planted slopes (-0.0285 y radio, -0.0096 y optical) and a planted step of -0.02 come back within 10 per cent. Say how many discs, lone and companions you have.

## 6. Rows (each footing)
Main; optical left out; radio tilt 60 to 80; radio beyond 60 Mpc; the most crowded tenth of each sample out; lone by 0.75 Mpc; each telescope alone; optical alone; z of the optical discs below / above 0.05. **Placebo:** y counted at the same place on the sky but 25 Mpc nearer and farther.

## 7. After that: try to break it
Marked **after the fact**. What ordinary thing could make b and a what you find? At least: star masses off with place (add colour, size, surface brightness as terms; use WISE light instead), gas lost in crowds, random motions and distances near groups, the neighbour catalogue's own limit, satellites hidden among the LONE. Give sizes in the units of b. Say which is strongest.

## 8. Hand back, in this folder
Programs `b_*.py` (no absolute paths, no names), outputs `b_*.out` / `b_*.json`, and `REPORT.md`: at most 60 lines, plain English, first line what you knew beforehand, then counts, controls, main table, rows, attacks, choices this page left open, how sure you are. Each program should finish in about a minute. Commit nothing. Change nothing outside this folder.
