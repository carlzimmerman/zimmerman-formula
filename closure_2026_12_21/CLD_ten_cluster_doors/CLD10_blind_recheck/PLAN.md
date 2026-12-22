# CLD10 plan: blind recheck of JCF1, written before any chi-square of this lane

**What I know.** The totals (form B 22.30 / 20.42, standard cosmology 28.15 / 26.10, 17 rows) and the words, from `../FROZEN_CRITERIA.md`; JCF1's row list, terms and sizes from its
`FROZEN_CRITERIA.md`; the approximate row values from the November lanes and the CLD criteria. So I am blind to how the totals were built, not to the answer.
**Not opened** until `joint_first.json` exists: JCF1's results, scripts and cache; LSC1, MIC1 and CFF1 (anything); `cld_joint.py`.

## Rows (17), data over form B in dex, h 0.672 and 0.686, canonical = alt on the cluster path
- **HSC (2: outer 1.9-3.05 Mpc, inner 0.5-1.4 Mpc):** own read-out of ESH1's three redshift stacks; form B per cluster from ESH1's `formb_full`, SBC1 stars (Akino + 7 %), GLC3's M1 gas.
- **KiDS-Legacy (7: IN-Mall 0.15-0.46; MID T1-T3 0.46-1.42; OUT M1-M3 1.42-3.0 Mpc):** KLC1's stored per-cluster shear at h 0.70, my own model per cluster with its own star share (the record uses
  one share per key), its catalogue-optical offset as miscentring, reduced shear. Calibration: the survey's own table (arXiv 2503.19441, table 1): m per bin -2.3, -1.6, -1.1, +2.0, +3.0, +4.5 % and mean
  redshifts, as a factor per lens redshift. Error: 1000 cluster bootstraps, kept as a full covariance of the seven rows (shared clusters included). Check: KLC1's amplitudes over GLC3's cached M1 predictions.
- **LoCuSS, CCCP, CLASH, XXL, SPT, eFEDS (2):** GLC3's stored M1 rows and bootstrap errors. Check: own per-cluster aperture masses for LoCuSS, CCCP, XXL. **X-COP:** GLC3's mean, error rms/sqrt(12).
- Responses to gas, stars and outskirts: numerical, row by row, from the same functions (gas x 10^+-0.04; stars x 10^+0.176; M1 against the record's outskirts).

## Errors (dex, 1 sigma), each decided here
| term | rows | centre | size | why |
|---|---|---|---|---|
| shear scale KiDS, HSC (two) | KiDS; HSC, eFEDS, XXL | 0 | 0.055 | excess of the published same-cluster difference over its own noise: sqrt((0.0835^2 - 0.029^2)/2), arXiv 2402.08456. The surveys state 0.01-0.02. **Partly circular: the clusters are the graded ones.** So p is also given for every size from 0.01 to 0.08 |
| the same in mass rows | eFEDS, XXL | | x 1.4 if the row is a mass, x 1 if it is shear | mass at fixed radius goes as shear^1.4. eFEDS is graded in shear (CAG5 `e1_cell`), XXL in mass |
| own lensing scale | LoCuSS; CCCP; CLASH; SPT | 0 | 0.017; **0.030**; 0.034; 0.031 | 4 %; **CCCP states 6 % at z 0.2 rising to 12 % at 0.55 on M500 (1502.01883), not 2 %**; 8 %; 7.5 % |
| hydrostatic masses | X-COP | +0.026 | 0.041 | non-thermal pressure of about 6 % at R500 in X-COP itself; true mass higher |
| pointed gas scale | all | 0 | 0.020 | as JCF1 |
| eRASS1 gas at low counts; eFEDS gas (two) | KiDS, HSC; eFEDS | see right | see right | priors 0 +- 0.035 each, tied by the measured difference +0.048 +- 0.033 (GPC1). Nothing measured says which side is off, so the shift is shared: eRASS1 truly lower by 0.017, eFEDS truly higher by 0.017, +-0.029, correlation from the same three numbers. 82-85 % of these clusters have under 100 counts, so GS4's bright-cluster zero does not cover them |
| star scale | all | 0 | 0.10 on the stars | as JCF1 |
| gas beyond R500 | all | M1 | M1 minus record | as JCF1; P24 as a variant |
| missing in the HSC stacks: scatter between clusters and large-scale structure | HSC | 0 | 0.024 outer, 0.018 inner, correlation 0.6 | 0.11 dex / sqrt 62 = 0.014, plus shear noise of structure along the line of sight, about 1 Msun/pc^2 on the stack against a signal near 22 (outer) and 75 (inner); ESH1 says the covariance was left out |
| rows that share clusters | LoCuSS-CCCP 18, LoCuSS-CLASH 3, CCCP-CLASH 4 | | correlation 0.4 x shared / sqrt(n1 n2) | the same line of sight and gas; 0.4 checked on the 18 pairs |
| eFEDS's two points | | | CAG5's shared slope: correlation 0.77 | |
| standard cosmology only: baryons kept | all | 0.90 | 0.024 | 0.85-0.95 |

## Method
1. Main: shared offsets fitted with priors; the KiDS rows in linear shear (their noise is Gaussian in shear, not in its logarithm; OUT-M1 has a signal-to-noise near 2), the others in dex. Statistic: minimum of squared residuals plus
   squared prior pulls. p from chi-square with 17 degrees of freedom and from 20,000 simulated data sets put through the same fit.
2. Second route: r^T C^-1 r in dex. Third: the same with every KiDS row in dex.
3. Constant share: one free factor. Standard cosmology: halo mass from the same baryons / (0.90 x 0.157), NFW, neighbours' term for the shear rows.
4. Mutation: the four pointed rows moved by -0.10 dex must read p < 0.0027. Power: a cold share wrong by 25 % must cost 9 or more.
Words: p >= 0.05 CONSISTENT, 0.0027-0.05 TENSION, below INCONSISTENT; lane word as in the criteria (chi-square within 3 of JCF1's and the same word = CONFIRMED).
After the first number: open JCF1 and compare; patterns; p against the shear size; the single change that would bring every row inside 2.
