# CLD08 stars: are the clusters' stars undercounted? **NO POWER**

**Not shown.** Counting galaxies gives fewer stars than the record assumes, a heavier star scale gives more, and the two cancel: the sum is +0.00 +- 0.10 dex. The count also **missed its known answer** (it reads published clusters 0.18 dex low), so by the combination rule this lane does not enter as it stands.
Leaving it out is the kinder choice for form B: with the lane in, its chi-square rises by 3. In no version tried do the stars lower form B's chi-square by more than 0.3.

| part | star mass against the record's share S1, dex | by PLAN.md's numbers | word claimed |
|---|---|---|---|
| (a) galaxies counted, same Chabrier scale | -0.223 +- 0.075 (statistics alone 0.018) | OVERCOUNTED | NO POWER (known answer missed) |
| (b) star scale, fixed in PLAN.md before any cluster | +0.18 +- 0.08 | UNDERCOUNTED | UNDERCOUNTED on this part alone (literature, no cluster in it) |
| (c) light between galaxies, 18 % +- 10 instead of 7 % | +0.042 +- 0.037 | HOLDS | HOLDS |
| sum | -0.001 +- 0.099 | HOLDS, 0.001 from NO POWER | NO POWER |

## (a) The count
180 eRASS1 clusters, z 0.03 to 0.20, DESI DR1 group table, members inside R500, ring 2 to 4 Mpc subtracted, missing spectra weighted back, faint end added, sphere. `LOGMSTAR` is a Chabrier mass (FastSpecFit, h = 1); it was moved by 0.084 dex onto the single-burst scale S1 uses.
| lg gas mass | clusters | counted / S1's relation, dex | stars / gas: counted (no light between galaxies) | S1 (with its 7 %) |
|---|---|---|---|---|
| < 12.2 (printed only) | 20 | -0.294 +- 0.066 | 0.659 | 1.387 |
| 12.2 to 12.8 | 48 | -0.170 +- 0.035 | 0.322 | 0.510 |
| 12.8 to 13.2 | 64 | -0.220 +- 0.028 | 0.182 | 0.324 |
| > 13.2 | 48 | -0.275 +- 0.032 | 0.115 | 0.231 |

Central galaxies apart (144 of 160 found): -0.023 dex in the sum, -0.096 in the median, scatter 0.45. The gap is in the satellites (-0.288). Siena atlas, 90 centrals: the table is 0.14 mag fainter, one or two hundredths of a dex of the whole; refilling 29 suspiciously faint centrals moves the headline by +0.015.

## Checks
- **Known answer 1, S1's own shares: PASS** (0.323; 0.577 / 0.318 / 0.222; HSC 0.231).
- **Known answer 2, clusters with published stars: FAIL.** Kravtsov's three -0.067 +- 0.044; eight LoCuSS clusters -0.217 +- 0.053; all eleven -0.18 +- 0.04 against a line at 0.15. In the same (K) band the eight miss by -0.14 +- 0.07. One cluster (A2204, central absent from the table) decides pass or fail; it is not dropped.
- **Mutation, random positions: 1.0 +- 0.3 % of the real sum is left.** Below the 5 % line, but 3 errors from zero where PLAN.md asked for 2. In a second random set the satellites leave 0.3 +- 0.4 % and chance "centrals" 0.3 +- 0.1 %.
- **Second route, light times a colour ratio: PASS** (-0.234). The table's own redshifts -0.225; nearer / farther than z 0.12 both -0.227; only galaxies above 1e10, as in the source of S1, -0.284; on the column's own scale -0.141.
- **Is light missing?** (added after) No sign to r = 19.5: a count from KiDS photometry and photometric redshifts, no spectra, gives the same light (+0.003 +- 0.017 dex, 66 clusters); 93 to 97 % of KiDS's light is in the table inside R500, as in the ring outside.
- **Same code on nine of the clusters S1's relation was made from: -0.36 +- 0.08.** Their single lensing masses are noisy, but much of (a) may be a difference of method, not eROSITA clusters poor in stars.

## (b) The scale
Dynamics +0.23 (ATLAS3D, Posacki, MaNGA), spectral lines +0.14, averaged over a cluster's galaxies; bracket 0 to +0.29. **The dynamical values assume an NFW halo**; the law's own boost inside the galaxies (15 to 18 %) is close to that halo's share (11 %), so they would change little. The framework's elliptical rows ask for the same: SQM1
+0.11 to +0.21 canonical, to +0.19 alt; EIM1 +0.03 to +0.25. Several published coefficients are recalled, not read. The label "Chabrier" covers a factor 2 in mass per light, so (a) and (b) are only safe added together.

## (c) Light between galaxies
Published shares 7 to 45 %, median 18 %, mostly recalled. Taken as 18 +- 10 % inside R500.

## The 17 rows: change of lg(data / prediction), h 0.672 (h 0.686 the same to 0.001)
| row | form B: lane | form B: (b)+(c) | standard: lane | standard: (b)+(c) |
|---|---|---|---|---|
| KiDS inner; middle cool, mid, hot | +.001; -.002, +.001, +.004 | -.012; -.038, -.032, -.022 | +.001; -.002, +.001, +.006 | -.035; -.053, -.045, -.037 |
| KiDS outer light, middle, heavy | -.018, +.002, +.006 | -.046, -.044, -.028 | -.018, +.002, +.007 | -.075, -.051, -.036 |
| HSC outer, 0.5-1.4 Mpc | +.015, +.013 | -.059, -.051 | +.010, +.009 | -.038, -.034 |
| eFEDS 2e14, 5e13; XXL | +.007, -.034; +.005 | -.089, -.138; -.073 | +.004, -.019; +.004 | -.053, -.079; -.068 |
| LoCuSS, CCCP, CLASH, SPT, X-COP | -.031, +.008, +.006, -.028, -.001 | -.031, -.031, -.024, -.028, -.018 | -.029, +.008, +.008, -.021, -.001 | -.029, -.031, -.031, -.021, -.025 |

| joint fit, chi-square (p) at h 0.672 / 0.686 | form B (canonical and alt agree to 0.01) | standard cosmology |
|---|---|---|
| before | 22.30 (0.173) / 20.42 (0.253) | 28.15 (0.043) / 26.10 (0.073) |
| **the lane, (a) + (b) + (c)** | **25.48 (0.084) / 23.17 (0.144)** | **29.21 (0.033) / 26.80 (0.061)** |
| (a) alone | 24.84 (0.098) / 23.15 (0.144) | 29.76 (0.028) / 27.94 (0.046) |
| (b) alone; (c) alone | 22.59 / 20.21; 22.18 / 20.19 | 28.07 / 25.48; 27.95 / 25.78 |
| (b) + (c), the count left out | 23.05 (0.148) / 20.53 (0.248) | 28.44 (0.040) / 25.68 (0.081) |
| (a) on the eRASS1 rows only | 34.48 (0.007) / 31.67 (0.017) | 33.42 (0.010) / 30.58 (0.022) |

Heavier stars, (b) + (c), do lower the survey rows, but the pointed rows sink too: LoCuSS goes from -1.7 to -3.8 on lensing error alone. Largest lensing-only score, form B: HSC +6.1 before, +6.7 with the lane; standard cosmology: eFEDS +5.3 and +5.3.

**KiDS's own 15 keys on LSC1's calibrated shear, stars x 1.78:** G-OUT-all -0.73 / -0.54. The break SBC1 saw on the uncalibrated shear (-2.03) is gone, and no key newly passes 2 at x 1.5, x 1.78 or with the lane. G-OUT-M3 was already over 2 (+2.41) and stays so except at x 1.78 (+1.61 / +1.81).

## Why this could be wrong, and what would settle it
The count may simply read low: published counts disagree with each other by as much as (a). Raised by the known answer's miss, the sum is +0.18 and form B's fit 23.94 (0.121) / 21.54 (0.203). Coma is not in the footprint. Not done: a check cluster by cluster against the source of S1 (needs the star masses per cluster of Akino et al. 2022,
supplementary table, well under 1 MB), K-band counts of the eRASS1 clusters, and a full correction for big central galaxies.

Files: `cld08_scale.py` (8 s), `cld08_count.py` (16 s), `cld08_known.py` (14 s), `cld08_lost.py` (47 s), `cld08_rows.py` (3 s), in that order; `shifts.json` (planned), `shifts_without_count.json` ((b) + (c)); DEPARTURES.md. Information only, adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
