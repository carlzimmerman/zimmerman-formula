# JCF1 FROZEN CRITERIA: with every input measured and every input's error counted, does form B's unchanged cluster rule fit all cluster samples at once?

Written 2026-12-21, committed alone before any script of this lane exists and before its joint number is computed.

## Why
Every earlier cluster line asks each sample for |score| <= 2 with the lensing error only. The gate card's key "is stat-only: no model, gas or
calibration error is in it" (M3A1). The prediction itself is built from measured gas and stars, which have errors, several of them shared between
samples. This lane asks one question once: is the whole set acceptable, with those errors in and their sharing kept?

## Disclosure (not blind)
Every row's value is known from earlier lanes. The error terms below were listed after knowing which way the rows lean. To limit the freedom: each size
comes from a named source, none is fitted, central values are the measured ones even where they work against form B, and the answer is printed with
each term removed. Hand estimate before any run: p between 0.1 and 0.4. This lane cannot change G13a, whose registered line is per key.

## Rows (17; data over form B in dex; both h; both footings printed, never pooled)
Measured stars (SBC1 primary). Gas inside R500 as measured. Gas beyond R500 = GLC3's model M1 (built on measured outskirts; it was not adopted there and is
not adopted here).

| rows | source |
|---|---|
| KiDS-Legacy, calibrated: IN-Mall; MID T1, T2, T3; OUT M1, M2, M3 | LSC1 cell LEG_bin_G0 with its own registered errors; prediction x GLC3's stored M1 / record ratio at the row's star share |
| HSC eRASS1: outer level, 0.5-1.4 Mpc level | GLC3 |
| eFEDS 2e14, 5e13 | GLC3; their covariance from CAG5's slope error, cov = (s1^2 + s2^2 - (0.602 x 0.14)^2) / 2 |
| XXL, LoCuSS, CCCP, CLASH, SPT | GLC3 |
| X-COP | GLC3 mean, error rms / sqrt(n) |

These KiDS rows share no galaxies between radial bands and no clusters within a band.

## Shared errors (dex; 1 sigma; Gaussian)
| term | rows | centre | size | source |
|---|---|---|---|---|
| shear scale of KiDS; shear scale of HSC (two separate terms) | KiDS; HSC, eFEDS, XXL | 0 | 0.059 each | the smallest equal error that makes the published 0.0835 disagreement a 1 sigma event: 0.0835 / sqrt 2. Says nothing about who is right |
| own lensing scale | LoCuSS; CCCP; CLASH; SPT | 0 | 0.017; 0.012; 0.033; 0.031 | arXiv 1507.04493 (4 %); 1502.01883 (2 % and 2 %); 1507.04385 (5 % and 6 %); 2009.07591 (7.5 %) |
| hydrostatic assumption | X-COP | 0 | 0.041 | 10 %, a round value; swept |
| gas scale of the pointed telescopes | all rows | 0 | 0.020 | Chandra / XMM gas 0.99 +- 0.02 (1406.6831), doubled |
| eRASS1 gas against pointed gas | KiDS, HSC, eFEDS | -0.017 (gas truly lower) | 0.032 | GDC1 |
| deep eFEDS gas against eRASS1 gas | eFEDS | +0.048 (eFEDS truly higher than its own value by this) | 0.033 | GPC1, sample D-eF |
| stellar masses | all rows | 0 | 0.10 dex on the star share | population-model spread; swept to 0.20 |
| gas beyond R500 | all rows | M1 | the whole M1 minus record difference | GLC3 |

Response of a row to a gas shift: -1.15 (K2S1 1.18, CAG5 1.2), swept 1.0 and 1.3. Response to stars: from GLC3's and SBC1's stored star variants, row by row.

## Statistic and words
chi-square = r^T C^-1 r, C = row errors + shared errors as outer products, no fitted parameter, 17 degrees of freedom. The worse of the two h sets the word.

| p | word |
|---|---|
| p >= 0.05 | **CONSISTENT** |
| 0.0027 <= p < 0.05 | **TENSION** |
| p < 0.0027 | **INCONSISTENT** |

**Power gate.** The same statistic must reject a constant cold share wrong by 25 % either way (chi-square rise >= 9) and "no cold share" (p < 1e-6). If not, the
word carries [LOW POWER]. The constant share the data ask for is printed with its error.

[FRAGILE] if the word changes under any of: KiDS right (HSC scale fixed at +0.0835 +- 0.029, KiDS at 0 +- 0.010); HSC right (the mirror); shear scales 0.030 each; record outskirts;
all input errors halved; stars 0.20; eRASS1 gas centre 0; X-COP error 0.020; gas response 1.0 / 1.3; any one sample left out.
Printed too: no input errors at all, and GLC3's P24 outskirts.

## Same rules for standard cosmology
Halo mass from the same baryons, M_b(<R500) / (0.90 x 0.157), NFW (the record's CAG2 / CAG5 test), same stars, same error terms plus 0.024 dex for the depletion factor
(0.85-0.95). Stored rows where they exist (LoCuSS, CCCP, CLASH, XXL, SPT, eFEDS); HSC, KiDS and X-COP computed here with the record's own functions. Compared on the common rows only.
Also printed: whether the rows ask for a share that rises toward light clusters (one extra parameter), the pattern gas loss would give.

## Checks
- KA1: every row read back equals the value printed in its lane (1e-3 dex). KA2: the M1 ratio applied to KiDS-1000 returns GLC3's own row-20 scores (0.05).
- KP: 20,000 mock data sets drawn from C give p < 0.05 in 5.0 +- 0.7 %.
- MUTATE: the four pointed rows moved by -0.10 dex must read INCONSISTENT.

Adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; cold dark energy is a gravitating field component, never a particle.
