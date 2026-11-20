# CAG4 (blind): form B on eRASS1 x HSC-SSP stacked lensing: NOT EVALUABLE (frozen check K2 failed by 0.003 dex)

**Word: NOT EVALUABLE.** Check K2 failed on one of its two legs. My NFW code fits the paper's own Fig. 12 NFW curve to 0.005 dex, and it recovers the quoted mass to 1 %. The second leg is the green single-NFW curve at the quoted c200 = 1.16. There the fit leaves 0.0230 dex at 0.1 Mpc, against a bound of 0.02. The quoted c is a posterior summary: with c free the curve fits to 0.010 dex at c 1.22. No bound was relaxed (AMENDMENTS.md).

**With K2 set aside (labelled, not the word):**
- The outer level at 2.26-3 Mpc reads **STILL FAILS**, not FRAGILE.
- The inner level at 0.5-1.4 Mpc **also STILL FAILS**.
- The anchored shape **PASSES**.

The data sit about +0.22 to +0.29 dex above form B at every radius from 0.5 to 3 Mpc, so this is a level offset and not an outer-shape excess. LCDM passes all three statistics: on the paper's WL masses, on the catalogue M500, and in the paper's own fits.

Post-result diagnostic (not graded): the eRASS1 catalogue gas fractions for these clusters are low, with a median MGAS500 / M500^WL of 0.07-0.09. With the gas set to 0.12-0.145 x M500^WL, form B's level reaches the data (L_IN +0.05 / -0.03, L_OUT +0.08 / -0.02). The deficit therefore tracks the catalogue gas normalisation.

kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. No scorecard row was edited.

## Data
- **Source:** Okabe et al. 2025, arXiv 2503.09952, Fig. 6. These are the stacked ΔΣ_+ profiles of the 63 eRASS1 association clusters (misassociated and poor-fit clusters excluded) on HSC-Y3 shapes.
- **Bins:** three redshift bins, 0.1-0.2 (26 clusters), 0.2-0.4 (20) and above 0.4 (17). Each has 12 log bins from 0.1 to 3 h70^-1 Mpc, physical.
- **Extraction:** I read the profiles myself from the vector PDF drawing operators. Calibration residual is 4e-6 (x) and 2e-5 (y) dex.
- **Cluster list:** the paper's table, matched by name to eRASS1 primary v3.2. All 63 matched. One cluster has no MGAS500, so its gas was imputed. One has a catalogue z of 0.35 against the paper's 0.49. Both are covered by the drop bracket.

## Table
Values are log10(data / model) in dex, combined over the three z bins (inverse variance, diagonal errors), with Z in brackets.

| model | IN 0.5-1.4 Mpc | OUT 2.26-3 Mpc | anchored A = OUT - IN |
|---|---|---|---|
| form B ZN4, f* 0.034 (canonical = alt) | +0.223 +- 0.020 (+11.0) | +0.289 +- 0.038 (+7.6) | +0.059 +- 0.043 (+1.4) |
| form B ZN4, f* 0.0615 (canonical = alt) | +0.211 +- 0.020 (+10.4) | +0.275 +- 0.038 (+7.3) | +0.057 +- 0.043 (+1.3) |
| form B OTA1 rule, f* 0.034 / 0.0615 | +0.227 / +0.216 | +0.233 / +0.220 | -0.001 / -0.002 |
| Newton on baryons, f* 0.034 | +1.096 (+54) | +1.025 (+27) | -0.077 (-1.8) |
| LCDM (a): paper M500^WL, D19 c + two-halo | +0.008 +- 0.020 (+0.4) | -0.004 +- 0.038 (-0.1) | -0.014 (-0.3) |
| LCDM (b): catalogue M500, D19 c + two-halo | +0.017 (+0.8) | +0.006 (+0.2) | -0.010 (-0.2) |
| K3: paper's per-cluster NFW fits (one-halo) | +0.018 (+0.9) | +0.014 (+0.4) | -0.004 (-0.1) |

Per z bin, form B ZN4 f* 0.034 at OUT reads +0.349 +- 0.049 (z 0.1-0.2), +0.230 +- 0.068 (z 0.2-0.4) and +0.114 +- 0.120 (z > 0.4). At IN it reads +0.254, +0.184 and +0.200.

**Brackets, form B ZN4 f* 0.034** (as IN / OUT / A):
- equal weights: +0.212 / +0.277 / +0.058
- no qd unit map (h 0.70 native): +0.264 / +0.330 / +0.058
- two clusters dropped: +0.216 / +0.284 / +0.059
- OUT-WIDE band 1.7-3 Mpc: OUT +0.248, A +0.023

No bracket flips any word, so nothing is FRAGILE.

Footings: canonical (a0 9.3603e-11) and alt (1.132e-10) give identical cluster predictions, because the footing does not enter ZN1's "fs" path. Both were run and graded.

## Checks
- **K1 extraction: PASS.** Calibration is below 0.002 dex, each set has 12 points, and the bin counts 26 / 20 / 17 match the table.
- **K2 NFW code and units against the paper's Fig. 12 curves: FAIL.**
  - Magenta leg: M200 3.14e13 against the quoted 3.1e13, maximum residual 0.0053 dex (passes).
  - Green leg, c fixed at 1.16: maximum residual 0.0230 dex against the 0.02 bound (fails).
- **K3 known-answer (the paper's own per-cluster NFW fits, stacked with the frozen weights, reproduce the data): PASS.** L_IN is +0.018 +- 0.020.
- **K4: PASS.** The two-halo term is 1.30 / 1.45 / 1.59 against DR6's 1.29 / 1.44 / 1.60. The closed-form NFW agrees with colossus to 4e-8.
- **MUTATE (data profiles cyclically permuted among the z bins): BITES.** Form B's L_IN moves by +0.115, +0.149 and -0.263 dex. The bound is > 0.05 in at least two bins.
- **Hand estimate:** I expected L_IN about 0.0, L_OUT about +0.2, LCDM about 0 and Newton about -0.9.
  - L_OUT and LCDM came out as expected.
  - L_IN came out 0.22 dex higher than expected.
  - Newton's sign was written backwards in the estimate: data / Newton is +1.1 dex, which is the expected size.

## Post-result diagnostics (`cag4_posthoc.py`; no word changes)
- **D1:** median MGAS500 / M500^WL is 0.072 (z 0.1-0.2), 0.088 (z 0.2-0.4) and 0.068 (z > 0.4).
- **D2:** form B with gas = f_gas x M500^WL. Note that this uses the LCDM-NFW lensing mass to set the baryons, so it is circular as a test.

  | f_gas | L_IN | L_OUT |
  |---|---|---|
  | 0.100 | +0.119 | +0.169 |
  | 0.120 | +0.046 | +0.077 |
  | 0.145 | -0.028 | -0.016 |

- **D3:** the green curve with c free is an NFW with c200 1.22, fit to 0.0099 dex.

## Limits
- Errors are diagonal and read from the figure. The LSS covariance is not published, so the Z values are optimistic.
- There is one 2.26-3 Mpc annulus per z bin.
- The stack weights are a proxy: an n(z) model gives n_bg of 5.4-12 per arcmin^2, against the paper's 2-12. Equal weights move the numbers by 0.01 dex.
- The catalogue MGAS500 is model-based and low against hydrostatic f_gas. Form B's level scales close to linearly with the gas.
- No neighbours' baryons are added to form B. RT20 sizes that at -0.006 to -0.045 dex in the outer band.
- Reduced shear and miscentring are not modelled, for every model alike.
- This is the whole association sample, not the record's top gas tercile.

## Run (python3 -I, from this folder)
| step | command | runtime |
|---|---|---|
| download (once) | arXiv e-print and PDF of 2503.09952 into `_external_data/cag4/` | 11 MB total |
| extraction | `python3 -I cag4_extract.py` | 0.3 s |
| grade | `python3 -I cag4_grade.py` -> `cag4.out`, `cag4_results.json` | 6.0 s |
| MUTATE | `python3 -I cag4_grade.py --mutate` -> `cag4_MUTATE.out`, `cag4_results_MUTATE.json` | 6.0 s |
| post-result diagnostics | `python3 -I cag4_posthoc.py` -> `cag4_posthoc.out` | 7.4 s (re-runs the grade in-process; identical outputs) |
