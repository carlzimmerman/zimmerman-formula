# MDS1: NOT DECIDABLE. No dispersion route makes the MUSE-DARK cubes decide a0(z) under the law while gas is unmeasured, and even rotation-dominated discs stay sensitive to a 30 % asymmetric-drift error

kappa = 1/2 FITTED. Not theory closed. Nothing here says the data favour the framework. No cold component, no particle. Adopts nothing. **Synthetic only: no real cube byte was read, and no cutout is requested.**

Criteria `MDS1_CRITERIA.md` (local effa9a2c55), committed alone before any script or number. Not blind (FN3c, A0ZB4 and the sample's v/sigma counts were read first). One run per arm, no departure. Opened on the owner's "open a dispersion lane for the MUSE cubes".

## Design
- FN3's engine and 71 templates.
- Realistic gas: planted Sigma_HI 6.0 x 10^N(0, 0.15), fitted at 6.0. No gas ingredient exists (FN3c's lookup).
- Fresh seeds, S/N 30.
- Three gate candidates:
  - D1: population sigma_0 prior, 30 +- 10 km/s (Ubler et al. 2019).
  - D2: the rotation-dominated subsample, v22 / sigma_0 >= 2.0, 48 galaxies.
  - D12: both.
- D4, the forecast: an independent sigma_0 for each galaxy at +- 5 km/s.
- Excluded on structure (criteria): a sigma_0 taken from a model-free fit of the same cube adds no information. An AD-form test needs an independent mass.

## K2 (`mds1_D*.out`)
| arm | (a) bias by third | (b) flat slope | (c) rise of 0.60 | (d) MUTATE bites | (e) grader | sigma_0 error 16-84 % |
|---|---|---|---|---|---|---|
| D1 prior | **+0.182** / -0.006 / -0.039 | **-0.318** | **+0.145** | yes | **FAIL** (flat TENSION, rise BAND CONSISTENT) | -6.2 / +5.3 |
| D2 v/sigma >= 2 | **+0.082** / **-0.070** / +0.052 | **-0.201** | **+0.282** | yes | **FAIL** (rise BAND CONSISTENT) | -11.1 / +6.4 |
| D12 both | **+0.167** / -0.006 / **+0.091** | **-0.263** | **+0.213** | yes | **FAIL** | -5.3 / +7.3 |
| D4 sigma_0 +- 5 (info) | **+0.140** / +0.009 / -0.001 | **-0.234** | **+0.271** | yes | **FAIL** | -3.9 / +4.0 |

**K2 fails for every candidate.** The mutation bites everywhere (-0.33 to -0.64 dex). The machinery is live, and the signal is lost.

## Attribution gate P1' (`mds1_P1prime.out`; information, because nothing passed K2)
A planted +30 % AD error shifts the fitted Delta in every third, relative to the same-seed flat run:
- rotation-dominated subsample: -0.110 / -0.236 / -0.097 (D2), -0.088 / -0.217 / -0.078 (D12);
- full sample: -0.088 / -0.240 / -0.110 (D1).
The line is 0.05, so P1' **FAILS** on every sample. Cutting to v/sigma >= 2 does not make the read insensitive to the AD coefficient. A 30 % AD error moves the level by 0.1-0.24 dex, the same size as A0ZB3's gap (a0 x 0.70 is 0.155 dex). So a level read on these cubes can't separate an AD error from a0. That is A0ZB4's question, and the answer is no, here too.

Lean: `MDS1.lean` exit 0; `MDS1_MUTATE.lean` (D2's third-1 bias 0.0702 claimed to pass) exit 1.

## Reading
- **This refines FN3c.** There, with gas known exactly, holding sigma_0 at truth cleared lines (a)-(c), and FN3c said "not HI". With realistic gas, even sigma_0 known to 5 km/s per galaxy (D4) fails: the rise comes back at 0.27, and the flat slope is -0.23. **The degeneracy is joint.** The cubes decide only if both gas and dispersion are pinned per galaxy. Neither alone suffices on these data.
- **Recovered slopes are seed-sensitive.** FN3b got 0.465, and these seeds give 0.15-0.28. With per-galaxy errors of +-0.2-0.3 dex and 48-71 galaxies, the K2 slope lines are near their noise. That is itself a reason the test is not decidable at S/N 30.
- **What would decide it:**
  - per-galaxy gas, resolved HI or CO, for M* 1e8-1e9.5 at z 0.6-1.4 (not available; future SKA / deep ALMA), **and**
  - per-galaxy dispersion at a few km/s (JWST NIRSpec IFU or AO), **or**
  - deeper cubes together with both;
  - otherwise the z ~ 2.5 deep-MOND point (CFG689 P6).
  - For the level-gap attribution: an independent mass (a dynamical-free M*, gas included), so that the AD coefficient is no longer degenerate with mass.
- It doesn't say the survey's rise is wrong, or that A0ZB3's gap is AD. It says these cubes can't tell.

## Files
`MDS1_CRITERIA.md`, `mds1.py`, `mds1_{D1,D2,D12,D4,ADS2,ADS12,ADF1}.{out,json,jsonl,progress,time}`, `mds1_p1prime.py`, `mds1_P1prime.out`, `MDS1.lean`, `MDS1_MUTATE.lean`, `MDS1_lean.out`, `MDS1_MUTATE_lean.out`. Compute: 170-740 s per arm, niced, single thread.
