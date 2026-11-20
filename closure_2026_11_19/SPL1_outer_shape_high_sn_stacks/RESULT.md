# SPL1 outer shape on high-S/N cluster stacks: KiDS-1000 AMICO STILL FAILS [FRAGILE]; KiDS-DR3 AMICO PASSES; DES Y1 redMaPPer STILL FAILS [FRAGILE]. Against LCDM, no stack is flat. Row 20's KiDS flattening is not reproduced on another KiDS stack

Criteria are in `FROZEN_CRITERIA.md`, frozen before extraction (hashes and UTC times in `FROZEN_SHA256.txt`). Amendments A1-A2 are in `AMENDMENTS.md`, written after extraction and before any model was compared with data. The lane is not blind. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. The scorecard is not edited, no rule is proposed, nothing is committed.

## Verdict per stack
The statistic is r = L(1.4-3 Mpc) - L(0.5-1.4 Mpc), where L is the inverse-variance mean of lg(data/model) over the band (dex). Form B is the record's BASE chain, as row 20 grades it, with f* 0.034 / 0.0615. The canonical and alt footings give one profile in "fs" mode.

| stack (shear) | graded stacks | r form B | Z | r LCDM (paper mass) | r Newton on baryons | data slope 1.4-3 Mpc | form B / LCDM slope | word |
|---|---|---|---|---|---|---|---|---|
| row 20 graded stack, eRASS1 M3 (KiDS-1000), reference | 1 | about +0.16 | (+4.4 on level) | about +0.08 (RT20 bands, catalogue M500) | | -0.39 +- 0.33 | -1.34 / | FAILS |
| **KA** AMICO x KiDS-1000, g_t, arXiv 2602.07114 | 6 | **+0.091 / +0.089 +- 0.030** | +3.1 / +3.0 | +0.018 +- 0.030 (Z +0.6) | -0.004 | -1.05 +- 0.28 | -1.46 / -1.21 | **STILL FAILS [FRAGILE]** |
| **KB** AMICO x KiDS-DR3, Delta Sigma, Bellagamba+19 | 7 | **+0.029 / +0.027 +- 0.031** | +0.95 / +0.87 | -0.034 +- 0.031 (Z -1.1) | -0.080 | -1.12 +- 0.30 | -1.41 / -1.17 | **PASSES** |
| **DY** DES Y1 redMaPPer, Delta Sigma, McClintock+19 | 11 | **+0.083 / +0.080 +- 0.020** | +4.1 / +4.0 | +0.013 +- 0.020 (Z +0.6) | -0.022 | -1.51 +- 0.15 | -1.40 / -1.16 | **STILL FAILS [FRAGILE]** |

Mass-matched subset (paper mass >= 3e14 M_sun, form B f* 0.034):
- KA: +0.056 +- 0.047, PASSES.
- KB: -0.042 +- 0.047, PASSES.
- DY: +0.089 +- 0.033 (Z +2.75), STILL FAILS.
- LCDM on the same subsets: -0.002, -0.078, +0.047.

What flips each [FRAGILE] word:
- KA flips to PASSES with form B + LCDM's two-halo term (+0.057, Z 1.9) or doubled miscentring. It flips to NO VERDICT (|Z| > 2 but r < 0.08) with gas H at the lensing mass, or with f_gas 0.145.
- DY flips to NO VERDICT with form B + two-halo (+0.053, Z 2.6), the 0.4 lognormal mass scatter, gas H at the lensing mass, H + 0.04, f_gas 0.145, or doubled miscentring.
- No bracket turns either word into PASSES-equivalent agreement with the data's own LCDM-like shape.

## Answer
1. **Which stacks fall as form B predicts.** KiDS-DR3 AMICO falls as form B predicts (PASSES). So do the mass-matched KiDS-1000 AMICO stacks. With OCS1 / OCS1R, that adds the two HSC-Y3 SZ stacks.
2. **Which stacks sit flatter than form B.** KiDS-1000 AMICO and DES Y1 sit flatter than form B's base chain by +0.08 to +0.09 dex. That is about half of row 20's +0.16, and the words are FRAGILE. LCDM at the papers' masses fits all three shapes to within 1.1 sigma. So this is form B's base profile falling too steeply beyond about 1.4 Mpc for these mostly lower-mass (1.5-3e14 M_sun) optical stacks. Up to two thirds of it is the two-halo / neighbour term that the base chain leaves out. It is not a flat data profile: the data slopes are -1.05, -1.12 and -1.51, against -0.39 on the graded stack.
3. **Is the KiDS flattening seen on another KiDS stack?** The frozen KiDS line reads "KiDS FLATTENING SEEN" on KA, because KA's word is STILL FAILS. It is **not "form B's alone"**, though: DES Y1, a non-KiDS shear, shows the same +0.08 dex. And against LCDM, KiDS-1000 AMICO is +0.018 +- 0.030, where the graded stack is about +0.08. **So KiDS-1000 shear does not flatten a different cluster sample's outer profile.** Row 20's extra flatness, beyond what LCDM shows and with its data slope of -0.39, appears on none of the five independent stacks. It stays specific to the record's eRASS1 x KiDS stack.
4. **For row 20.** Row 20's shape failure (+0.16) does not replicate at its size anywhere. A smaller, FRAGILE +0.08 offset against form B's base chain does recur on two large optical samples (KA, DY), and adding the two-halo term mostly removes it.

## Checks
- **K-FB**: `spl1_formb.profiles` equals OCS1's `formb_profile` exactly (max relative difference 0). PASS.
- **K-MIS** (reported): the miscentring integrator reproduces the record's / NFW Delta Sigma from Sigma to 0.03 % at 0.3-5 Mpc.
- **K1** (LCDM at the paper's mass reproduces the paper's fit). PASS on all three:
  - KA: |Z_r| 0.6.
  - KB: Z -1.1, L_A +0.07 dex.
  - DY: Z +0.6, L_A -0.004 dex.
- **K1b** (reported; the paper's own drawn best-fit curve through the same statistic, data as plotted):
  - KB: -0.007, against my LCDM -0.034 (difference 0.026).
  - DY: +0.044, against +0.013 (difference 0.032).
  - Both are within 0.05.
- **NULL**: r = 0 exactly. **INJ** (row-20 ramp of 0.16 dex): recovered the analytic value to 6e-17. Power: KA Z 4.8, KB 3.6, DY 4.8.
- **MUTATE** (radii read as comoving): it bites on all three. Combined form B r moves as follows, and K1 then fails on KA and DY:

  | stack | r as graded | r under MUTATE |
  |---|---|---|
  | KA | +0.091 | +0.130 |
  | KB | +0.029 | +0.112 |
  | DY | +0.083 | +0.128 |

- Extraction: vector PDF drawing lists. Axis fit residuals are below 2e-6 dex on KA, 8e-4 on KB and 1e-4 on DY. Every expected point was found except two undrawn (negative) KB points. Amendment A1 excludes the one graded stack that has a missing point inside a band.

## Limits
- **Covariance.** No paper publishes its covariance as numbers. Errors are diagonal: KA and DY are inflated by 1.3; KB, whose paper states its off-diagonal terms are consistent with noise, is not inflated. Stacks are combined as independent, although they share sources within a redshift bin, so the combined Z values are optimistic. The 1.0 / 1.5 inflation brackets do not change any word.
- **Lensing-calibrated masses.** These are optical samples with LCDM lensing-calibrated masses. Form B's gas comes from FR1's line H at 0.8 x M500 (lensing), not from measured gas. The level, and some of the shape, moves with the gas bracket.
- **Single-cluster stacks.** Each stack is modelled as one cluster at its mean mass and effective z. A lognormal 0.4 scatter is bracketed.
- **Miscentring.** Optical centres are miscentred. The miscentring uses the papers' priors / typical values and is applied equally to every model. Turning it off raises r(form B) by about +0.02 to +0.03, and doubling it lowers r by about 0.04.
- **KA reduced shear.** KA is reduced shear. The models are mapped with an assumed KiDS n(z) (median about 0.7); switching the kappa term off changes r by -0.003.
- **DY boost.** DY uses the paper's boost model; without the correction r rises by +0.014.
- **Bands.** Bands hold 2-4 points per stack (DY 2 per band).
- **Not graded.** ACT-DR5 x KiDS-1000 (raster figures only), HSC-Y1 CAMIRA (no per-stack mass), and stacks below 1e14 h^-1 M_sun (listed in `spl1.out`).

## Run commands (python3 -I, nice 19, one process, peak RSS 0.38 GB; 22 MB downloaded to `_external_data/spl1/`)
- `python3 -I spl1_extract.py ../../_external_data/spl1`: about 1 s. Writes `spl1_extracted.json` and `spl1_extract.out`.
- `python3 -I spl1_grade.py`: 19 s. Writes `spl1.out` and `spl1_results.json`.
- `python3 -I spl1_grade.py --mutate`: 19 s. Writes `spl1_MUTATE.out` and `spl1_results_MUTATE.json`.
- Helpers: `spl1_formb.py` (OCS1's predictor, read only, plus Sigma and the baryons-only twin), `spl1_lin.py` (OCS1's two-halo projection, exec'd read only), `spl1_inspect.py` (figure structure).
