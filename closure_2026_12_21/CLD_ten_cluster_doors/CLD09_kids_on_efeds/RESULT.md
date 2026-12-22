# CLD09: KiDS weighs eFEDS's clusters

**Word: KIDS CONFIRMS HSC [FRAGILE].** Both footings and both h: the ratio does not depend on them.

A second telescope finds the same shear. On 139 eFEDS clusters KiDS-Legacy reads 0.93 of what HSC's masses predict, **r = lg(KiDS / HSC) = -0.032 +- 0.056 dex** (KiDS 0.043, HSC's mass scale 0.034, KiDS's calibration 0.010).
The 0.21 dex that would clear the misfit is excluded at 3.2 sigma. This hurts form B: the eFEDS misfit does not come from HSC's shear. **Two of my own checks failed**, and one of them could undo the word (see "Why it could be wrong").

| clusters | KiDS / HSC, dex | total error | -0.21 excluded at | word |
|---|---|---|---|---|
| all 139 (10.2 sigma signal) | -0.032 | 0.056 | 3.2 sigma | KIDS CONFIRMS HSC |
| 83 above 1e14 M_sun (row 2e14) | -0.018 | 0.059 | 3.3 sigma | KIDS CONFIRMS HSC |
| 56 below 1e14 M_sun (row 5e13) | -0.089 | 0.121 | 1.0 sigma | NO POWER |

The light clusters carry the largest misfit, and for them KiDS alone cannot decide.

## The same clusters against the two models (0.67 to 3 Mpc, lensing over prediction, dex)
| | h 0.672, KiDS | h 0.672, HSC | h 0.686, KiDS | h 0.686, HSC |
|---|---|---|---|---|
| form B, measured gas, all (canonical and alt give the same) | +0.217 +- 0.043 | +0.248 | +0.227 +- 0.044 | +0.259 |
| standard cosmology, same baryons, all | +0.131 +- 0.043 | +0.163 | +0.138 +- 0.043 | +0.169 |

Errors: KiDS noise and cluster scatter only. The joint fit's scale errors (shear 0.059, gas 0.038, stars 0.038, pointed gas 0.023) bring them to about 0.09 (by hand), so KiDS alone puts these clusters above form B at about 2.3 sigma. Standard cosmology is low as well, by less.
Gas limits: taken as gas +0.212; those 18 clusters left out +0.238; the paper's gas relation for every cluster +0.257 (h 0.672).

## The eFEDS rows and the joint fit
| row, form B, h 0.672 / 0.686 | HSC (record) | both surveys | KiDS alone |
|---|---|---|---|
| eFEDS 2e14 | +0.273 / +0.284 | +0.267 / +0.278 | +0.255 / +0.266 |
| eFEDS 5e13 | +0.389 / +0.399 | +0.375 / +0.385 | +0.299 / +0.310 |

shifts.json holds the combined weighing: -0.006 (2e14, KiDS weight 0.33) and -0.014 (5e13, weight 0.16), both models, both h, no extra error.
| joint fit, chi-square for 17 rows (p) | before | shifts.json in | KiDS alone |
|---|---|---|---|
| form B, h 0.672 (alt the same) | 22.30 (0.173) | 21.97 (0.186) | 20.59 (0.245) |
| form B, h 0.686 (alt the same) | 20.42 (0.253) | 20.10 (0.269) | 18.83 (0.339) |
| standard cosmology, h 0.672 | 28.15 (0.043) | 26.56 (0.065) | 19.59 (0.296) |
| standard cosmology, h 0.686 | 26.10 (0.073) | 24.52 (0.106) | 17.65 (0.411) |

The tool cannot take a smaller error. With the combined error put in, and each survey's scale term acting by its weight, form B reads 22.38 / 20.47 and standard cosmology 30.28 / 28.40: **the small gain in the middle column is then gone.** "KiDS alone" looks better mostly because its errors are larger.

## Checks
- Known answer PASS: stored shear, cross shear, error, weight and leakage of 13 (KiDS-Legacy) and 15 (KiDS-1000) eRASS1 clusters in this field returned to 1e-6 or better. My HSC prediction returns the paper's own stacked curve (figure 11) to 1 %, and form B's rows come back to 0.0001.
- Mutation PASS, exactly on its line: a signal 0.21 dex lower, on the real sources with shapes turned at random, is called READS LOWER in 90 of 100 trials (line 90); the full signal CONFIRMS in 93.
- Closure PASS 0.990. Cross shear PASS -0.066 +- 0.085. Shifted positions PASS -0.007 +- 0.019 (20 sets).
- KiDS-1000 PASS: r = -0.065 +- 0.060, same word; against KiDS-Legacy on 135 common clusters -0.032 +- 0.043.
- **Unbinned second route FAIL**: r = +0.000 +- 0.040, 0.035 from the main route against a line of 0.03. Without random points the two differ by 0.005, so the gap is the noise of the random points.
- **Source bins FAIL**: see next.
- 22 other choices: 20 keep the word. NO POWER for the record's sum-over-sum estimator (-0.083 +- 0.069) and for 1.42 to 3 Mpc alone (-0.112 +- 0.089).

## Why it could be wrong
1. **The three source-redshift bins disagree** around these clusters: KiDS / HSC 0.93 +- 0.16, 1.32 +- 0.15, 0.55 +- 0.13 (p 0.0005). It looks like noise: 14,732 bright galaxies in the same field give 1.02, 1.07, 0.90 (p 0.47), and KiDS-1000's shapes around the same clusters 0.94, 0.90, 0.68 (p 0.29). I have not explained it.
   If KiDS's error is stretched to cover it (x 2.8), the total error is 0.124 and **the word becomes NO POWER**.
2. Near and far clusters differ: 0.73 +- 0.12 below z 0.3, 1.16 +- 0.13 above (2.4 sigma).
3. This tests HSC's shear, not the gas, the stars, or the link from X-ray light to mass. The two surveys see the same sky, so chance structure along the line of sight is partly shared.

## What would change it
HSC's own shapes around these clusters, in the same radial bins, would replace the model of the HSC signal by its data (HSC-SSP S19A shape catalogue, GAMA09H field; public; size not checked; not on disk). Deeper shear for the 56 light clusters would decide the 5e13 row.

## Files
PLAN.md (hashed before any eFEDS shear), DEPARTURES.md (D1 to D3 before, D4 to D7 after the number was seen; D4: Bahar et al.'s gas is for H0 67.74 and is converted). Order: cld09_extract.py, cld09_shear.py, cld09_templates.py, `cld09_shear.py pack`, cld09_checks.py, cld09_bins.py; those need the catalogue cut-outs (CLD09_SCRATCH).
**Main script: `python3 -I cld09.py`, about 10 s, needs only cld09_sums.npz (3 MB) and the json files here.** kappa = 1/2, 5.41 and L* FITTED; footings never pooled; information only, adopts nothing.
