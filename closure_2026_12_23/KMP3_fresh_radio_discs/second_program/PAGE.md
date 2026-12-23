# PAGE for the second program: fresh discs and crowds

2026-12-23. Frozen before the second program exists. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Two footings, never pooled: **canonical** a0 = 9.36e-11, **alt** a0 = 1.13e-10 m/s^2.

## 0. Rules
A first program is being run on the same discs. You are not told its answer. **Do not open** anything in the folder above this one, nor `closure_2026_12_22/KMP1*`, `KMP1B*`, `closure_2026_12_23/OPC1*`, any `RESULT.md`, git history or memory folders. An index you may have been handed names the result of OLDER discs; say on the first line of your report what you knew of old discs and whether you met anything about these ones. Write your own code: numpy, scipy, pandas only.

## 1. Files (from the top of the repository)
- `_external_data/kmp3/fresh.csv`: 5,309 discs, column `set` = one, edge, cf4. `ra dec` place; `D` distance (Mpc); `cz` heliocentric (km/s); `lmhi` log hydrogen mass; `egas` its error; `W50 W20` widths (km/s; cf4 has only one, in W20); `inc` tilt (deg); `lms` log star mass; `gr` colour; `d26` size (arcmin); `snr`; `w1` WISE flux; `r0` r light less dust.
- `real_research/data/2mrs_catalog.csv`: big galaxies: place, K magnitude, cz.
- `second_program/numbers.json`: width calibration, usual gas share.

## 2. Speed, law, miss
- W = the larger of W20 and W50 (main run). log V = log 150 + p0 + p1 log10(W / (2 sin i) / 150) + lean x, with `width_fashi` for all three sets.
- Gas Mg = 1.33 M_HI; mb = log10(Ms + Mg); x = log Mg - log Ms - usual(mb), polynomial `usual_gas_share` (highest power first), mb kept in 8.5 to 11.5.
- Ring r = 1.10 R, R = 10^(0.506 lmhi - 3.293) / 2 kpc. b = G (1.12 Ms + 1.28 Mg) / r. V^2 = (b + sqrt(b^2 + 4 a0 r b)) / 2. Star mass spread 0.12 dex: average log V over it. (Moving each mass for the uneven numbers of discs may be left out; say so.)
- Miss e = log V - log V_law. S = d log V_law / d log a0, by steps of +-0.1 dex.
- **Each set on its own, one robust fit** (weights fall as 1/|miss| beyond 1.5 spreads): level and slope with mb in each 0.25 dex from 9 to 11.5 (level only under 60 discs); x, x^2; tilt and square; log D, square, cube; a step at dec 32.375 if both sides have at least 30 discs. Spread = 1.4826 times the middle absolute miss (about the middle) in that mass step.
- u = miss / spread, **pulled in to +-3 (not dropped)**, then the mean taken out within each of ten steps of D (equal numbers) and side of dec 32.375.

## 3. Crowding
2MRS cz to the frame of the microwave background (369.8 km/s toward l 264.02, b 48.25), D = cz / 70, kept 5 to 140 Mpc, M_K below -24. N = number within 8 Mpc of the disc (its place and listed D), own entry (within 1 arcmin and 300 km/s in cz) left out. n = N over its mean at like distance in that set (quadratic in D, not below 0.1). **y = log10(1 + n).**
**LONE:** no such galaxy heavier than the disc's stars (log mass = -0.4 (M_K - 3.28) - 0.2) within 1 Mpc across (angle times D) and 1,000 km/s in cz, own entry left out.

## 4. Numbers
- **q** = weighted slope of the reading e / S on y (weights (S / spread)^2), a common mean and all terms of section 2 free again. Equivalent: fit u = q (S/spread) y + m (S/spread) + terms/spread + group levels. Three sets joined by 1/error^2.
- **q_lone** the same among LONE. **q_bare** with log10(d26 D) and its square, and log10(W20/W50) (kept 0 to 0.6) and its square, among the terms (cf4: size only).
- **Error:** whole cubes of 40 Mpc drawn again, common to the three sets, or shuffles of u within the groups if larger.
- **shift and share:** your own way of telling a shift of ALL discs by the same reading from a growing SHARE of far too slow discs (without the pulling in). Any likelihood or quantile method will do; test it on made-up effects first.

## 5. Order
(1) Counts per set, lone counts. (2) Controls with shuffled u only, saved: 100 shuffles give mean q within 3 errors of 0; slopes of -0.10 and +0.10 planted before the clean-up come back within 10 per cent. (3) Only then the real numbers, both footings. (4) Rows: W50; each set alone and each left out; snr 15 and up; D beyond 60 Mpc; most crowded tenth of each set out; counts at the same place 25 Mpc nearer / farther (placebo); star masses from WISE light (level set to the colour ones).

## 6. After that: try to break it, marked after the fact
What ordinary thing could make or hide what you find? At least: random motions (distances come from redshifts), star masses off with place, dust in edge-on discs, a second galaxy in the beam, wrong partners, one big cluster. Sizes in units of q. Say which is strongest.

## 7. Hand back, in this folder
Programs `s_*.py` (no absolute paths, no names), outputs, `REPORT.md` (at most 60 lines, plain English, first line as in section 0). Each program about a minute at most. Commit nothing. Change nothing outside this folder.
