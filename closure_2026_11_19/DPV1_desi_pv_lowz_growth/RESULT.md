# DPV1 RESULT: low-redshift growth (DESI DR1 peculiar velocities, z_eff 0.07; growth index), graded

**f sigma8 (z 0.07): PASSES / PASSES (canonical / alt), not FRAGILE. Growth index (Cortes et al.): STILL FAILS / STILL FAILS,
and LCDM and w0wa STILL FAIL it the same way. Low-z growth does not separate the framework from LCDM or w0wa (largest
separation 0.51 sigma in f sigma8, 0.25 sigma in gamma).**

TEST lane. Criteria `FROZEN_CRITERIA.md` written before any graded measurement was read. Adopts nothing, relabels nothing,
registers nothing. Footings graded separately. Nothing committed by this lane.

## Prediction used (the record's own; no new growth model)
Form B's linear content as CO1 computed it (closure_2026_11_09/CO1_form_b_cosmology_computed, RESULT 3408454953): CLASS at
F1A's B2 cold best fit per footing, cold component clustering as pressureless matter, flat background with constant rho_DE;
CO1's own `fs8` function. In the linear regime this is GR growth: the framework's growth differs from LCDM only through
its fitted parameters (sigma8 0.8405 / 0.8429 against 0.8076 for Planck 2018).

## Data (read after the freeze)
- D3 consensus, arXiv 2512.03230 / 2512.03229: f sigma8(z = 0.07) = 0.4497 +- 0.0548 (governing row).
- D1 maximum-likelihood fields (2512.03229): 0.483 (+0.080 / -0.043 stat) +- 0.018 sys -> 0.483 +- 0.064 symmetrised.
- D2 correlation functions (2512.03230): 0.391 +- 0.081.
- Definition: f sigma8 is a sampled parameter at z_eff; the papers compare it with Planck LCDM "at the effective redshift"
  (0.446 / 0.449), so the model is read at z = 0.07 with sigma8(z), as frozen. Little fiducial dependence at z 0.07.
- G1: gamma = 0.633 +- 0.024, Cortes, Medeiros, Batista, arXiv 2611.15881, w0waCDM background, Planck + f sigma8
  compilation + DESI BAO + Pantheon+. The abstract says the f sigma8 compilation is what drives the departure from 0.55.

## Rows (pull = (model - data) / sigma)

| model | fs8(0.07) | D3 | D1 | D2 | gamma (z 0.05-0.95) | G1 pull | word fs8 / gamma |
|---|---|---|---|---|---|---|---|
| form B canonical | 0.4607 | +0.20 | -0.35 | +0.87 | 0.5498 | -3.47 | PASSES / STILL FAILS |
| form B alt | 0.4620 | +0.22 | -0.33 | +0.88 | 0.5498 | -3.47 | PASSES / STILL FAILS |
| LCDM Planck 2018 | 0.4415 | -0.15 | -0.65 | +0.63 | 0.5556 | -3.22 | PASSES / STILL FAILS |
| w0wa DR2 + DESY5 | 0.4339 | -0.29 | -0.77 | +0.53 | 0.5528 | -3.34 | PASSES / STILL FAILS |
| w0wa DR2 + Pantheon+ (bracket) | 0.4338 | -0.29 | -0.77 | +0.53 | 0.5531 | -3.33 | PASSES / STILL FAILS |

The DESI PV papers' own gamma (0.58 +- 0.11, PV + ShapeFit) was added after the freeze and is reported only: every model
pulls -0.22 to -0.27 against it. The two gamma measurements disagree with each other by about 0.5 sigma of the wider one
but put GR in opposite places (inside 1 sigma vs outside 3 sigma).

**Separation:** form B minus LCDM: +0.019 / +0.020 in f sigma8 (0.35 / 0.37 sigma of D3); form B minus w0wa: +0.027 / +0.028
(0.49 / 0.51 sigma); gamma differences 0.003 to 0.006 (0.13 to 0.25 sigma of G1). **Does not separate anything.** The
f sigma8 difference is the sigma8 offset of form B's fit (about +4 %), not a growth law difference; it would need an
error near 0.01 (5x smaller than DR1) to reach 2 sigma.

**Reported only, P-H (FINAL4's derived history H_A, already EXCLUDED by the forest):** read from its committed D ratios at
z 0.295 and 0 (no re-integration), it gives f sigma8(0.07) = 0.332 / 0.333 (x 0.72 of form B), pull -2.15 / -2.12 against
D3: the low-z PV point would also disfavour that history (NO VERDICT band by the words), in the same direction FINAL4 found.

## Known answers
KA1 CO1's BGS fs8 reproduced (0.490596 vs 0.490604; 0.491940 vs 0.491949): PASS. KA2 CO1's DESI fiducial at z 0.295
(0.470327): PASS. KA3 LCDM gamma 0.5556 in [0.545, 0.56]: PASS. KA4 (post hoc, reported): this engine's Planck LCDM
fs8(0.07) = 0.4415 against the papers' 0.446 / 0.449; the 1 % gap is smaller than 0.1 sigma of D3 and does not move a word.
Independent hand check: Omega_m(0.07) = 0.361, f = 0.361^0.55 = 0.571, sigma8(0.07) ~ 0.809, fs8 ~ 0.462 (script 0.4607).

## What counts against
- w0wa comparator parameters transcribed from memory (PROVISIONAL); A_s and omega_b held at Planck values for them.
- Cortes et al.'s gamma is a full-background fit; this lane compares a model's effective gamma (mean of ln f / ln Omega_m
  over z 0.05-0.95), not a re-fit of their likelihood. The verdict needs only that form B's linear growth is GR-like (0.55).
- The G1 failure is not specific to the framework: it is the "gamma tension" of the f sigma8 compilation, shared by LCDM.
- Form B's linear content inherits CO1's caveats (tau free, amplitude not solved; sigma8 0.84 vs KiDS).

## Files
`FROZEN_CRITERIA.md`, `dpv1.py` -> `dpv1.json`, `dpv1.out`. CO1 and FINAL4 read only. Nothing downloaded.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
