# OCS1 independent outer cluster shear: MIXED as frozen. The graded stack's flat outer profile is not reproduced on independent HSC-Y3 shear; the absolute level hangs on the gas fraction

Criteria: `FROZEN_CRITERIA.md` (written before any independent point was compared with a model). Scripts: `ocs1_formb.py` (form B predictor, the record's code exec'd read-only), `ocs1_k1.py`, `ocs1_extract.py` + `tools/pdfvec.py` (vector-figure reader), `ocs1_grade.py`. Numbers: `ocs1_k1.json`, `extract.json`, `data_D1_z*.csv`, `data_D2.csv`, `ocs1.out`, `ocs1_results.json`, `ocs1_MUTATE.out`. Not blind. kappa = 1/2 and X FITTED. Cold dark energy, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. Row 20 is not edited.

## Data used (independent shear, read from the papers' vector PDF figures)
- D1 ACT DR5 SZ clusters x HSC-Y3 (arXiv 2407.08201, Fig. 7), three z bins of 32 (mean z 0.324, 0.567, 0.878), random-subtracted, mock errors.
- D2 Planck PSZ2 x HSC-Y3 (arXiv 2606.17984, stacked_model_fit), 19 clusters, per-cluster z and M_SZ (Table 1).
- Not used: eRASS1 x KiDS (same KiDS-1000 shear as the graded stack), eRASS1 x DES (raw reduced shear only), CLASH (Sigma, not Delta Sigma; gas masses not on disk), DES / HSC redMaPPer (gas only through LCDM lensing-calibrated masses). No tabulated outer profile exists in any of these papers' sources.

## Table (ZN4 chain = the record's graded chain; f* 0.034 / 0.0615; f_gas central 0.120, bracket 0.100-0.145)
| dataset | outer band (Mpc) | L_out = log10(data/pred), dex | Z_out | anchored (outer - 0.5-1.4 Mpc) | slope data / form B | word | LCDM calibrated / hydrostatic L_out |
|---|---|---|---|---|---|---|---|
| **graded KiDS x eRASS1 M3** (record) | 2.06-3 | +0.24 | +4.41 | +0.16 (bin 7 - bin 6) | -0.39 +- 0.33 / -1.34 | FAILS (row 20) | (RT20) |
| D1 z 0.32 | 1.95, 2.87 | +0.151 / +0.137 +- 0.042 | +3.07 / +2.84 | +0.05 | -1.05 / -1.22 | STILL FAILS [FRAGILE: PASSES at f_gas 0.145] | -0.003 / +0.081 |
| D1 z 0.57 | 2.42 | +0.117 / +0.102 +- 0.098 | +1.05 / +0.93 | -0.01 | -1.41 / -1.26 | PASSES | -0.120 / +0.029 |
| D1 z 0.88 | 2.02, 2.97 | +0.185 / +0.170 +- 0.222 | +0.7 | -0.12 | -1.91 / -1.38 | NO VERDICT (no power) | -0.098 / +0.051 |
| **D1 combined** | | **+0.147 / +0.133 +- 0.038** | +3.9 / +3.5 | | | **STILL FAILS [FRAGILE]** | -0.023 / +0.072 |
| D2 Planck x HSC | 2.45, 3.19 | -0.093 / -0.106 +- 0.040 | -2.57 / -2.98 | -0.05 | -1.23 / -1.11 | computed FAILS LOW [FRAGILE]; **NO VERDICT (K3 fails)** | -0.251 / -0.152 |

OTA1 rule (reported): D1 combined +0.118 / +0.105 (Z +3.1 / +2.8): NO VERDICT (over 2, excess < 0.12 dex); D1 z 0.32 NO VERDICT (f* cells disagree); D1 z 0.57 PASSES; D2 FAILS LOW (-0.113 / -0.125). Footings: identical in "fs" mode (one number serves canonical and alt).

Bracket ends, ZN4 f* 0.034: D1 z 0.32 runs +0.234 (f_gas 0.100) to +0.056 (0.145); D2 -0.002 to -0.186. Mass scatter 0.15 dex (D1): +0.133 / +0.098 / +0.168. D2 weights (1+z)^-2: -0.076.

## Universality answer: MIXED
- The frozen EXCESS UNIVERSAL line (two datasets STILL FAILS within 0.12 dex of +0.24) is not met. The frozen EXCESS NOT REPRODUCED line is not met either: D1 combined reads STILL FAILS at central f_gas (+0.15 / +0.13 dex), FRAGILE (PASSES at f_gas 0.145).
- **What differs from the graded wall:** on D1 the offset is an overall amplitude. The anchored residual, outer band minus 0.5-1.4 Mpc (insensitive to the baryon normalisation), is +0.05, -0.01, -0.12 by z bin and -0.05 on D2. On the graded stack it is +0.16. The independent profiles fall as steeply as form B and LCDM predict from 1 to 3 Mpc (slopes -1.05 to -1.41 against form B -1.1 to -1.4). The graded KiDS stack is flat there (-0.39 +- 0.33, 2.9 sigma from form B's -1.34). So the shape that makes row 20's wall is specific to the graded stack. The level offset on D1 runs through the gas scale: form B's absolute level moves with f_gas (about +-0.09 dex over the bracket). LCDM at the same hydrostatic mass (B = 1) is low by a similar +0.07 to +0.08 on D1, and only the lensing-calibrated LCDM mass (B = 1.3-1.6) fits.
- **Row 20 on independent data:** it does not survive as an outer-shape failure. As a level failure it survives FRAGILE on one dataset (D1) and runs the other way on D2, where the check K3 fails.

## Checks
- K1: predictor against the record's M3 2.06-3 Mpc bin: 0.576 against 0.578 (bin 6: 35.5 against 35.9). PASS.
- K2: axis calibration residual < 5e-5 dex on every axis; legend markers excluded. Point counts: D1 16, 17, 12 of 18 and D2 13 inside the axes. The rest are negative values a log axis does not draw. Every outer-band point was read. PASS for the bands used. Stated: negative points elsewhere are missing.
- K3: LCDM with the paper's calibrated mass on its own outer band: D1 Z -0.08, -1.42, -0.50, PASS. **D2 Z -8.47, FAIL, so D2 is NO VERDICT.** The likely cause is that Table 1's M_SZ is uncorrected for Eddington bias: the paper forward-models it over the mass function, and (1 - b) = 0.731 is not a per-cluster factor. That bias also inflates form B's gas for D2, so its FAILS LOW is not to be read. Post hoc, not graded.
- MUTATE (D2 x axis read as physical): L_out -0.093 -> -0.209, moves 0.116 > 0.05. BITES.

## Limits
- Gas comes from the hydrostatic f_gas scaling on SZ masses, not measured per cluster. It is the dominant uncertainty on the level, and it is why D1's word is FRAGILE. D1 uses the bin-mean mass; individual ACT masses were not read.
- Errors are diagonal. HSC off-diagonal terms are prominent beyond 3 h^-1 Mpc (paper's statement), so Z is optimistic.
- Miscentring and reduced shear are omitted for both models. The record's eRASS1 gas offset (+0.005) does not apply to SZ samples.
- Only two independent datasets have published masses and readable Delta Sigma beyond 2 Mpc. eRASS1 x DES / HSC (same clusters as the graded stack, independent shear) would be the decisive one; only reduced-shear figures are public.
